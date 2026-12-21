# cuFFTMpスパコン検証手順

この手順は、スラブ版とペンシル版の移植結果を再現可能な形で採取し、
次の修正と性能最適化に使うためのものです。最初は同一ノード内の2 GPUで
スラブ版を確認し、ペンシル版は4 GPUの2×2プロセス格子で確認します。

## 1. 実行環境の記録

サイトのモジュール名に合わせてHPC SDKとMPIをロードし、次の出力を保存してください。

```bash
module list 2>&1
which mpifort mpicxx nvcc cmake
mpifort --version
mpicxx --version
nvcc --version
mpirun --version
nvidia-smi
nvidia-smi topo -m
echo "CUFFTMP_HOME=$CUFFTMP_HOME"
echo "NVSHMEM_HOME=$NVSHMEM_HOME"
echo "LD_LIBRARY_PATH=$LD_LIBRARY_PATH"
```

cuFFTMpでは、同じノード内の全rankから同一の`CUDA_VISIBLE_DEVICES`が見える必要があります。
rankごとにGPUを一つだけ見せる設定にはしません。コードがノード内rank番号からGPU番号を選びます。
NVSHMEMの通信用スレッドがあるため、各rankには最低2 CPU coreを割り当てます。

HPC SDK付属の`nvshmem_bootstrap_mpi.so`は、同梱されるHPC-X向けです。
まずHPC SDK/HPC-Xの`mpifort`と`mpicxx`を同じビルドで使用してください。
サイト標準MPIを使う場合は、そのMPIに対して構築されたNVSHMEM bootstrap pluginが必要になることがあります。
`nvshmem_bootstrap_mpi.so`をロードできない場合は、NVSHMEMの`lib`を`LD_LIBRARY_PATH`へ追加し、
MPI ABIが異なる場合はサイト管理者に対応pluginの有無を確認します。

## 2. ビルド

```bash
cmake -S . -B build/cufftmp -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DUSE_MPI=ON \
  -DFFT_BACKEND=dft \
  -DFFT_DECOMPOSITION=slab \
  -DGPU_BACKEND=cufftmp \
  -DCUFFTMP_ROOT="$CUFFTMP_HOME" \
  -DNVSHMEM_ROOT="$NVSHMEM_HOME" \
  -DBUILD_TESTING=ON
cmake --build build/cufftmp --parallel 8
```

HPC SDK 25.3より前で`cufftMpMakePlan3d`が見つからない場合は、
`-DCUFFTMP_API=legacy`を追加して再構成します。

ペンシル版はcuFFTMp 11.4.0（NVIDIA HPC SDK 25.3）以降で構成します。

```bash
cmake -S . -B build/cufftmp-pencil -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DUSE_MPI=ON \
  -DFFT_BACKEND=dft \
  -DFFT_DECOMPOSITION=pencil \
  -DGPU_BACKEND=cufftmp \
  -DCUFFTMP_API=modern \
  -DCUFFTMP_ROOT="$CUFFTMP_HOME" \
  -DNVSHMEM_ROOT="$NVSHMEM_HOME" \
  -DBUILD_TESTING=ON
cmake --build build/cufftmp-pencil --parallel 8
```

## 3. 2 GPU正しさ確認

```bash
export NVSHMEM_SYMMETRIC_SIZE=8G
ctest --test-dir build/cufftmp -V -R cufftmp
```

次の二つが成功すれば、実時間・虚時間split-step、診断量、ARGLEの最小経路を確認できています。

- `cufftmp_splitstep_np2`
- `cufftmp_argle_smoke_np2`

ペンシル版では次も成功し、ログに`process_grid=2x2`が出ることを確認します。

```bash
ctest --test-dir build/cufftmp-pencil -V -R cufftmp_pencil_splitstep_np4
```

- `cufftmp_pencil_splitstep_np4`

CTestがサイトのGPU割り当てと合わない場合は、確保した計算ノード上で直接実行します。

```bash
mpirun -np 2 build/cufftmp/gp3d_test_cufftmp_splitstep
mpirun -np 2 build/cufftmp/gp3d_cufftmp tests/cuda_smoke.nml
```

## 4. 性能比較

同じノード、同じGPU型、同じ入力でrank数だけを変えます。

```bash
for np in 1 2 4; do
  mpirun -np "$np" build/cufftmp/gp3d_cufftmp tests/cufftmp_scaling_256.nml \
    | tee "cufftmp_np${np}.log"
done
```

`split-step timing`表の次の行を比較します。

- `nonlinear_local`
- `fft_forward_inverse`
- `kinetic_spectral`
- `allocation_and_other`
- `step_total`

初回は`256^3`で通信を含む基本動作を確認します。これで複数GPUが不利でも直ちに異常とは限りません。
その後、利用可能メモリに応じて`512^3`以上へ上げると分散化の効果を判断しやすくなります。

## 5. Slurm例

サイト固有のMPI起動方法が優先です。次は1ノード2 GPUの最小例です。

```bash
#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=2
#SBATCH --gpus-per-node=2
#SBATCH --cpus-per-task=2
#SBATCH --time=00:20:00

module purge
# module load <site MPI and NVIDIA HPC SDK modules>

export OMP_NUM_THREADS=1
export NVSHMEM_SYMMETRIC_SIZE=8G
export CUDA_DEVICE_ORDER=PCI_BUS_ID

srun --gpu-bind=none build/cufftmp/gp3d_test_cufftmp_splitstep
srun --gpu-bind=none build/cufftmp/gp3d_cufftmp tests/cufftmp_scaling_256.nml
```

## 6. フィードバックに含めるもの

次の内容があれば、API差異、NVSHMEM設定、数値誤差、通信時間のどこを直すべきか判断できます。

1. 環境記録の全出力
2. CMake configureとbuildの末尾
3. `ctest -V -R cufftmp`の全出力
4. `cufftmp_np1.log`、`cufftmp_np2.log`、可能なら`cufftmp_np4.log`
5. ジョブスクリプトと割り当てたnode、rank、GPU、CPU core数
6. エラー時は最初のエラーだけでなく、その前後を含む標準出力と標準エラー

## 7. Miyabi-Gでの立ち上げと規模の目安

Miyabi-Gは1ノード1 GPU（GH200のH100、HBM 96 GB）、ノード間はInfiniBand NDR200です。
複数GPUの最小検証はPBSの `debug-g` で2ノード、各1 MPI rankを指定して行えます。
施設の例では `#PBS -l select=2:mpiprocs=1` に相当し、`module load nvidia nv-hpcx` 後に
`mpiexec` で起動します。使用するSDKのcuFFTMpとNVSHMEM、同じMPIに対応したbootstrapプラグインを確認します。
環境設計書の `parallel.use_mpi` と `parallel.use_cuda` はともに `true` にし、
コンパイラフラグは使用するMPIラッパーのFortranコンパイラに合わせます。
[東大・システム仕様](https://www.cc.u-tokyo.ac.jp/supercomputer/miyabi/system.php)、
[東大・PBSジョブ例](https://www.cc.u-tokyo.ac.jp/events/seminar/files/20250116-5.pdf#page=9)

1. `GPU_BACKEND=cufftmp`、`USE_MPI=ON`、`FFT_DECOMPOSITION=slab` で上記の比較テストをビルドします。
   割り当て内で `mpiexec -n 2 build/cufftmp/gp3d_test_cufftmp_splitstep` を実行します。
   さらに同じSRP入力の短い実時間計算を1、2ノードで動かし、同じ時刻のSLF波動関数を比較します。
2. FFTはGPUバッファを渡す `cufftExecZ2Z` を使い、`CUFFT_COMM_MPI` のGPU間転送はNVSHMEMが担当します。
   ノード間の転送経路はNVSHMEMのtransportログで確認し、Nsight Systemsで通常ステップに
   波動関数全体のホスト転送が出ていないかを確認します。実行前の互換性確認点が二つあります。
   cuFFTMp 11.4.0ではFFT開始前に遠隔GPUのバッファを利用可能にする責任が呼び出し側にあり、
   現行の前進・逆変換ラッパーにはランク間のストリーム同期を明示していません。
   正しさの比較は詳細計測を切り、ランクの進行にずれがある条件も含めます。
   また12.6.0では `cufftXtSetSubformatDefault` をプラン作成前に呼ぶ必要があり、現行コードは作成後に呼びます。
   この版では順序の修正が必要です。[NVSHMEM通信](https://docs.nvidia.com/cuda/cufftmp/usage/nvshmem_and_cufftmp.html)、
   [11.4.0 FFTの同期条件](https://docs.nvidia.com/cuda/cufftmp/12.1.3/archive/11.4.0/api/index.html#cufftxtexec-cufftexec)、
   [12.6.0 プランの設定順](https://docs.nvidia.com/cuda/cufftmp/12.6.0/api/index.html#cufftxtsetsubformatdefault)
3. `tests/cufftmp_scaling_256.nml` は20ステップ、出力なし、詳細計測ありの切り分け用です。
   実効速度は詳細計測を切った同一入力で、初期化・診断・出力を含む壁時計時間も取り、
   1・2・4ノードで比較します。起動ログの `workspace_bytes` はrank 0のFFT作業域です。
   大きな格子に移る前に、全rank中の最大HBM使用量、SLFの保存と再読込を確認します。

### GPUに残るデータと高速化候補

| 場面 | 現状 | 測定・改善する箇所 |
| --- | --- | --- |
| 実時間の通常ステップ | GPU上で非線形半ステップ、分散順FFT、運動項、分散逆FFT、スケール、非線形半ステップ | 逆FFTのスケールを後半のカーネルに統合すると、複素配列の読み書き各1回を省ける。詳細計測時はステップごとにMPIバリア1回とデバイス同期8回が入る |
| 虚時間の規格化 | GPUの局所和1個をCPUに戻しMPI_Allreduce、係数をGPUカーネルに渡す | 各格子点から同一アドレスへのatomic加算をブロック内集約に変更し、GPUバッファでの集約と係数適用を比較する |
| Taylor–GreenのARGLE | 1反復に分散FFTが5回。収束判定時に3個の倍精度値をCPUに戻しSUM・MIN・MAXで各1回集約。正の許容値では毎反復判定する | 旧ψを保持したまま作業配列に1回コピーして更新し、旧ψ専用配列と二重コピーを削減できる。SRPではこの前処理全体を省ける |
| 診断と保存 | 初期と出力時に診断用の追加順FFT、倍精度3個のホスト集約。SLF保存時には各rankのψを戻し、実部・虚部に詰め直して同期出力 | 診断と全場保存の間隔を独立にし、必要な保存だけ行う。大規模では分割してバッファ転送・書き込みする方法も比較する |

### 倍精度の容量見積もり

均等分割でrankあたりの格子点数を `n = Nx Ny Nz / P` とします。各GPUの明示配列は、
ψ・診断用FFT配列・ポテンシャルで約 `40 n` バイトです。ARGLEを伴う初期化では複素配列4本が増え、
実時間計算終了まで約 `104 n` バイトを保持します。組み込みスラブのFFT作業域は通常 `16–32 n` バイト、
ノードをまたぐカスタムペンシルは概算 `48–64 n` バイトです。ペンシルでも実空間はzスラブのため
少なくとも `P <= Nz` が必要です。ホストは常時約 `24 n` バイト、SLFへの詰め直し中は約 `40 n` バイトを使います。
[NVIDIA・cuFFTMpの作業メモリ](https://docs.nvidia.com/cuda/cufftmp/usage/memory.html)

次表は1 GPUあたり80 GiBを配列とFFT作業域に使う計画値とし、スラブの作業域を大きい側で計算した候補です。
使用できるHBM、FFTプランが返す実際の作業量、NVSHMEM対称ヒープの構成で値は変わります。
前節の `NVSHMEM_SYMMETRIC_SIZE=8G` は小規模テストの例です。静的ヒープでは必要な対称バッファの合計に合わせます。
通常の `regular-g` は128ノードまで48時間、129～256ノードは24時間です。
[東大・キュー制限](https://www.cc.u-tokyo.ac.jp/supercomputer/miyabi/service/job.php)

| 立方格子 | SRP・実時間 | 初期ARGLEあり | 複素ψのSLF全体・1時刻 |
| --- | ---: | ---: | ---: |
| 1024³ | 1ノード | 2ノード | 16 GiB |
| 2048³ | 8ノード | 16ノード | 128 GiB |
| 4096³ | 64ノード | 128ノード | 1 TiB |
| 5120³ | 128ノード | 256ノード | 1.95 TiB |
| 6144³ | 256ノード | 通常枠超過 | 3.375 TiB |
| 8192³ | 通常枠超過 | 通常枠超過 | 8 TiB |

たとえば4096³・64ノードのSRPでは1 GPUあたり約56～72 GiB、6144³・256ノードでは約47.25～60.75 GiBです。
8192³・256ノードは小さい側でも112 GiB/GPUになるため、通常枠のHBMを超えます。
1024³・1ノード、2048³・8ノード、4096³・64ノードでは、出力時のホスト側一時配列がちょうど
2³¹個の倍精度実数になります。NVHPC Fortranでは大きな配列の64ビット添字設定と、
実際の格子サイズでのSLF書き出し・再読込も確認します。
[NVIDIA Fortran・大規模配列](https://docs.nvidia.com/hpc-sdk/compilers/hpc-compilers-user-guide/#large-dynamically-allocated-data)
必要な壁時計時間は積分ステップ数・分散FFT・出力間隔に依存します。これらのノード数はメモリの試算です。
