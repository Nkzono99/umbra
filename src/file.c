/*
 * One part of a file, written by a background thread: when the disks of a
 * shared file system are busy, a write of some hundred MB can take ten
 * seconds and more, and the calculation goes on meanwhile. The caller leaves
 * the data alone until umbra_file_end. The thread makes no MPI calls.
 *
 * Only one process of a node should do this for the same file: when 2 to 32
 * wrote at the same time, a write was stuck for 5 to 40 s now and then (one
 * run in ten on one Lustre file system, none on another).
 */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <fcntl.h>
#include <pthread.h>
#include <signal.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

/* Bytes in one write; one call cannot write more than 2 GB. */
enum { PIECE = 4000000 };

static struct {
  char *path;
  const char *head, *data;
  int64_t head_size, size, at;
} part;
static pthread_t thread;
static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
static int have_thread = 0, busy = 0, error = 0;

static int write_at(int fd, const char *data, int64_t size, int64_t at) {
  while (size > 0) {
    ssize_t n = pwrite(fd, data, size < PIECE ? (size_t)size : PIECE, (off_t)at);
    if (n < 0 && errno != EINTR) return errno;
    if (n > 0) {
      data += n;
      size -= n;
      at += n;
    }
  }
  return 0;
}

static void *writer(void *unused) {
  int failed = 0, fd = open(part.path, O_WRONLY | O_CREAT | O_CLOEXEC, 0666);
  (void)unused;
  if (fd < 0) {
    failed = errno;
  } else {
    failed = write_at(fd, part.head, part.head_size, 0);
    if (!failed) failed = write_at(fd, part.data, part.size, part.at);
    if (close(fd) != 0 && !failed) failed = errno;
  }
  if (failed) fprintf(stderr, "umbra: cannot write %s: %s\n", part.path, strerror(failed));
  pthread_mutex_lock(&lock);
  error = failed;
  busy = 0;
  pthread_mutex_unlock(&lock);
  return NULL;
}

/* Start to write head at the beginning of the file and data at the offset at; without a thread, write them now. */
void umbra_file_begin(const char *path, const char *head, int64_t head_size, const char *data, int64_t size, int64_t at) {
  sigset_t all, previous;
  part.path = strdup(path);
  part.head = head;
  part.head_size = head_size;
  part.data = data;
  part.size = size;
  part.at = at;
  busy = 1;
  sigfillset(&all);
  pthread_sigmask(SIG_SETMASK, &all, &previous);
  have_thread = pthread_create(&thread, NULL, writer, NULL) == 0;
  pthread_sigmask(SIG_SETMASK, &previous, NULL);
  if (!have_thread) writer(NULL);
}

int umbra_file_busy(void) {
  int b;
  pthread_mutex_lock(&lock);
  b = busy;
  pthread_mutex_unlock(&lock);
  return b;
}

/* Wait for the end; returns errno of a failed write, 0 if all is well or nothing was begun. */
int umbra_file_end(void) {
  int e;
  if (have_thread) pthread_join(thread, NULL);
  have_thread = 0;
  free(part.path);
  part.path = NULL;
  e = error;
  error = 0;
  return e;
}
