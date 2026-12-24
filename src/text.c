/*
 * Lines for the standard output, written by a background thread. When the
 * output goes to a file on a shared file system, a write can block for
 * seconds, and every other rank then waits for the one that prints. Here a
 * line only goes to memory; lines that come while a write blocks are written
 * together afterwards. The thread makes no MPI calls.
 *
 * After text_output.c of MPIEMSES3D (ea4b5a49), which does this for its files.
 */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <pthread.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

typedef struct {
  char *data;
  size_t size, capacity;
} buffer;

static buffer pending, writing; /* filled by the caller; being written */
static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t work = PTHREAD_COND_INITIALIZER, idle = PTHREAD_COND_INITIALIZER;
static int started = 0, have_thread = 0, busy = 0, error = 0;

/* Called with the lock held, which is released during the write. After an error the text is dropped. */
static void write_pending(void) {
  while (pending.size > 0) {
    buffer full = pending;
    size_t done = 0;
    int failed = error;
    pending = writing;
    pending.size = 0;
    writing = full;
    busy = 1;
    pthread_mutex_unlock(&lock);
    while (done < full.size && !failed) {
      ssize_t n = write(STDOUT_FILENO, full.data + done, full.size - done);
      if (n >= 0) done += (size_t)n;
      else if (errno != EINTR) failed = errno;
    }
    pthread_mutex_lock(&lock);
    if (failed && !error) fprintf(stderr, "umbra: cannot write the standard output: %s\n", strerror(failed));
    error = failed;
    busy = 0;
  }
  pthread_cond_broadcast(&idle);
}

static void *writer(void *unused) {
  (void)unused;
  pthread_mutex_lock(&lock);
  for (;;) {
    while (pending.size == 0) pthread_cond_wait(&work, &lock);
    write_pending();
  }
  return NULL;
}

/* Called with the lock held. Signals stay with the thread of the calculation. */
static void start_writer(void) {
  pthread_t thread;
  sigset_t all, previous;
  started = 1;
  sigfillset(&all);
  pthread_sigmask(SIG_SETMASK, &all, &previous);
  have_thread = pthread_create(&thread, NULL, writer, NULL) == 0;
  pthread_sigmask(SIG_SETMASK, &previous, NULL);
  if (have_thread) pthread_detach(thread);
}

/* Add text and return at once; without a thread the caller writes it. */
void umbra_text_add(const char *text, size_t size) {
  pthread_mutex_lock(&lock);
  if (!started) start_writer();
  if (pending.capacity - pending.size < size) {
    size_t capacity = 2 * (pending.size + size);
    char *grown = realloc(pending.data, capacity);
    if (grown == NULL) {
      fprintf(stderr, "umbra: no memory for the standard output\n");
      pthread_mutex_unlock(&lock);
      return;
    }
    pending.data = grown;
    pending.capacity = capacity;
  }
  memcpy(pending.data + pending.size, text, size);
  pending.size += size;
  if (have_thread) pthread_cond_signal(&work);
  else write_pending();
  pthread_mutex_unlock(&lock);
}

/* Wait until all text is written. */
void umbra_text_drain(void) {
  pthread_mutex_lock(&lock);
  while (pending.size > 0 || busy) pthread_cond_wait(&idle, &lock);
  pthread_mutex_unlock(&lock);
}
