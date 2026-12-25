# UMBRA

太陽風の中に置いた、プラズマを吸収する天体（月）と、その後流を解く 3 次元 MHD コード。
Seiji Zenitani 氏の [OpenMHD](https://github.com/zenitani/OpenMHD)（`3D_basic`、commit 5ac10be）から派生した。
OpenMHD の作者による版ではなく、ここでの変更と不具合の責任は UMBRA の側にある。

## 解いているもの

理想 MHD 方程式を、直交等間隔格子の有限体積法で解く。

| 部分 | 方法 | 由来 |
|---|---|---|
| 流束 | HLLD（ほかに LLF、HLL、HLLC、LHLLD） | OpenMHD の式を、行単位の SIMD に書き直し |
| 補間・時間積分 | 2 次の slope limiter、TVD RK2 | OpenMHD の式を、面ごとの掃引（`src/sweep.f90`）に書き直し |
| div B | GLM 法。面の Bn は GLM の Riemann 解の 1 つの値にそろえる（`common_bn`） | OpenMHD に追加 |
| 外側の境界 | 面ごとに周期・流入（太陽風）・流出 | 追加 |
| 天体の表面 | 半径 1 の球（階段状）。面の向こうを真空とみなした Riemann 解で吸収し、放出はしない | 追加 |
| 天体の内部 | プラズマなし。磁場だけが一様な抵抗で拡散する（RKL1 の super time stepping） | 追加 |
| 密度・圧力の下限 | 後流の希薄な所で効く。足した質量をログに出す | 追加 |
| 入出力 | namelist の入力、OpenMHD と同じ並びの出力、再開 | 書き直し |

入れていないもの: Hall 項、電子圧の分離、地殻磁場、粒子の効果、不等間隔格子と AMR。

単位は、長さが天体の半径 R、密度と速度が上流の値。圧力と B² は ρU² で割った値、時間は R/U。x が下流の向き。

## 使い方

```bash
make                      # Intel MPI（mpiifx）
mkdir -p run/data && cp examples/moon.nml run/ && cd run
mpirun -n 16 ../build/umbra moon.nml       # KUDPC では sbatch の中で srun を使う
python3 ../tools/plot_moon.py data/field-00002.dat slices.png
```

build は Intel の mpiifx（2023.2）で確かめた。C のコンパイラ（`cc`）も使う。GNU 用の設定（`make FC=mpif90 GNU=1`）は Makefile に置いてあるが、まだ通したことがない。

入力の項目と既定値は `src/config.f90` の先頭にある。知らない group の名前、範囲の外の値、`/` の忘れ、group の外の文字（注釈は `!` の後に書く）は、理由を出して止まる。出力は `tools/umbra_io.py` の `Snapshot` で読む。

並列は MPI だけ（1 コアに 1 rank）。rank の数は何でもよく、`n` を割り切らなくてよい。各 rank の箱は、仕事量の見積もりが
釣り合うように、始めに 1 回だけ切る（`src/boxes.f90`）。プラズマの箱と、天体の中の拡散の箱は別々で、コアが多いときは天体の周りの
rank がプラズマの箱を小さくして拡散を受け持つ。答えは切り方によらない。`np = 4, 2, 4` のように書くと等分割になる。終わりに、時間の内訳（全 rank の平均と、最も短い・最も長い rank）を出す。`dtout = 0` でファイル出力を止める（速さを測るとき）。
月の計算（192×120×120、32 rank、Xeon Max 9480）で 1 コアあたり毎秒 2.8×10⁶ セル・step（出力なし）。

場の file は、1 node あたり最大 16 rank が部分に分けて共有メモリに集め、node ごとに 1 つの裏のスレッドが書く（`src/output.f90`、`src/file.c`）。計算が待つのは集める間だけで、
次の出力までに書き終わっていなければ、そこで残りを待つ。書いている間の名前は `field-00001.dat.part` で、全部そろうと `field-00001.dat` になり、
ログに `output` の行が出る。書けないときは理由を出して止まる。集めたデータの分（file と同じ大きさ、全 node の合計）のメモリを余分に使う。

ログの `absorbed` は天体が吸収する質量、`added` は下限が足した質量（2 段分の和なので上限の見積もり）で、どちらも ρUπR² で割った値。

## 検証

`tests/run_tests.py` が、実行ファイルを外から動かして次を確かめる（16 コアで 2〜3 分。1 つだけなら `--only NAME`）。

| 見るもの | テスト |
|---|---|
| 答え | OpenMHD との一致 `loop`、Alfvén 波 `alfven`、衝撃波管 `shocktube`・`solvers`、静止した不連続 `jumps`、論文から独立に書いた Riemann 解法 `fluxes`、limiter の精度 `limiters`、拡散 `decay`・`diffusion`・`sphere`、天体の表面の流束 `surface`・`absorption` |
| 保存 | 質量・運動量・エネルギー・磁場の和 `conservation`、天体があるときの質量と磁場の収支 `budget` |
| 対称 | 一様流 `uniform`、回転と鏡像 `directions`、月の左右・上下 `symmetry`・`centred`、y と z の入れ替え `swapped` |
| 並列と出力 | rank の数 `ranks`、再開 `exact_restart`、出力の時刻 `times`、file の外側の層 `layer`、詰まった標準出力 `output` |
| 誤りの扱い | 下限 `floors`・`added`、意味をなさない入力 `refused`、書式 `accepted`、合わない・途中で切れた再開の file `continued`、検査付きの build `checked` |

新しい case は、始めの状態を `tests/harness.py` の `begin`・`steps` で file に書いて渡せる（例は `tests/states.py` と `tests/fluxes.py`）。
後流の縁は `tools/check_mach_cone.py` で速進波の Mach 円錐と比べる。

## 分かっている限界

- **表面が階段状なので、吸収量が幾何断面より多い。** 流れに平行な段の側面も音速の流れを吸うため。dx = 0.1 R で 6.7%、0.05 R で 4.7% 多い
  （段の投影面積の分は 0.6%）。
- **後流の軸上の密度は収束していない。** x = 4 R と 6 R で、dx を 0.1 R から 0.05 R にすると 0.066 → 0.044、0.135 → 0.069（上流比）と変わる。
  両側から来た流れがぶつかる薄い層が数セルしか無い。軸上の磁場の差は 1% 以内。
- **天体の抵抗は有限で、`rm_body`（= UR/η）が 0 の極限が絶縁体。** dx = 0.1 R の試験では、`rm_body` を 0.05 から 0.2 に
  すると、内部の前面の磁場が上流の 0.97 倍から 1.05 倍に、後面が 1.08 倍から 1.04 倍に変わり、後流の軸上（x = 2〜6 R）の変化は 1% 以内だった。
- **拡散の時間積分は 1 次。** 天体の中の磁場が速く変わる問題では時間刻みを確かめる。
- **MHD なので、磁力線に沿う膨張はイオン音波の流体の膨張になる。** 実際の後流の速度分布の異方性や両側からのビームは出ない。

## OpenMHD との違いで注意すること

派生元の `3D_basic`（5ac10be）には、ここで直した点が 3 つある。

1. `parallel.f90` のゴースト交換の型が 4 次元配列に 3 次元で作られていて、2 rank 以上では最初の変数しか交換されず、計算が止まる。
2. 並列の出力で、見出し（時刻と格子数）が 0 になった file が 1 つあった。`mpiio.f90` で複数の rank が見出しの近くを同時に書くためと見ている
   （原因は推定）。ここでは 1 つの rank だけが見出しと座標を書く。
3. HLLC・HLLD の流束が面の左右で別々の Bn を使い、法線速度が 0 の面では丸め誤差で値が跳ぶ。`common_bn = .false.` で元の扱いになる。

## ライセンス

GNU GPL version 3 以降（[LICENSE](LICENSE)）。OpenMHD の README は [README.OpenMHD.md](README.OpenMHD.md) に残した。
