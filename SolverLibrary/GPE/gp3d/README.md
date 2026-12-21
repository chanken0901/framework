# GP3Dソルバーパッケージ

> Windows（PowerShell）とLinux（bash）の共通コマンド対応は[`../../../docs/WINDOWS_LINUX_COMMANDS.md`](../../../docs/WINDOWS_LINUX_COMMANDS.md)を参照してください。cuFFTMp節のbashコマンドはLinux専用です。

このディレクトリは、SolverLibraryで管理するGP3Dパッケージの原本です。
数値計算モジュールと、薄い実行プログラムから構成されています。
ケースごとに生成される実行環境には、選択したプロファイルで必要なファイルだけがコピーされます。

## コード全体仕様書

物理モデル、数値解法、モジュールAPI、CPU/MPI/CUDA/cuFFTMpバックエンド、
入力、SLF出力、再スタート、ビルド、テストおよび拡張規約の詳細は、
[GPE/GP3Dコード全体仕様書（Markdown）](../../../docs/guides/GPE_GP3Dコード全体仕様書.md)を参照してください。
配布・閲覧用の[既存Word版](../../../docs/office/GPE_GP3Dコード全体仕様書.docx)は`docs/office/`に保管しています。

## ディレクトリ構成

| パス | 役割 |
| --- | --- |
| `src/common` | 共通の数値型 |
| `src/grid` | 周期境界を持つ直交格子 |
| `src/init` | Taylor-Green/ARGLEを含むGPE初期条件 |
| `src/fft` | 逐次および分散CPU FFTバックエンド |
| `src/gpu` | CUDA/cuFFTおよびMPI/cuFFTMpブリッジとFortranバインディング |
| `src/solver` | Split-operator法による時間積分 |
| `src/io` | 入力、SLF出力、再スタート読み込み |
| `src/mpi` | 実MPIモジュールと逐次実行用スタブ |
| `src/main` | CPU/MPI、単一GPU、複数GPU用エントリーポイント |
| `tools` | ビルド・実行ワークフローとParaView変換ツール |
| `tests` | バックエンドと再スタート機能のテスト |

`solver_manifest.yaml`が、このパッケージを組み立てるための公開された定義です。
各プロファイルには、コンポーネント、CMake定義、実行ファイル、追加テストが記述されます。
フレームワークの生成スクリプトは、この定義から必要ファイルを解決し、
Fortranモジュールの依存関係を検査してからコピーします。

NSEとGPEを同じ入口からビルド・実行する場合は、フレームワーク側の
`ScriptLibrary/BuildSolver/build_model.py`を使用します。共通`build.yaml`の
`selected_model: gpe`と、本マニフェストのプロファイル名を指定します。

ケースに依存するパラメータを、このパッケージ内へ追加しないでください。
初期条件の種類とそのパラメータは`cases/<case_id>/case.yaml`へ記述し、
フレームワークの入力アダプターを通してGP3Dのnamelistへ変換します。

## 対応している構成

- 検証用DFTまたはFFTWを使用するCPU逐次実行
- z方向スラブ分割と、局所DFTまたはFFTWを使用するMPI分散実行
- 2DECOMP&FFTとFFTWを使用するCPU MPIペンシル分割FFT
- MPI rank内のCPU処理をOpenMPで並列化するMPI+OpenMPハイブリッド実行
- CUDAとcuFFTを使用するNVIDIA GPU 1台での実行
- 1 MPI rankにつき1 GPUを使用する、CUDAとcuFFTMpによるスラブ／ペンシル分散実行

複数GPU版は`cuda_mpi_cufftmp`（スラブ）と
`cuda_mpi_cufftmp_pencil`（ペンシル）として独立しているため、
既存のCPU版および単一GPU版で使用しているケースYAMLの形式を維持できます。

## SRP初期条件による実時間計算

環境設計書で `models.gpe.simulation.scenario: smoothed_random_phase` を選ぶと、
KobayashiらのSRP_aに対応する入力を生成します。粗格子の各点に
`[-srp_phase_amplitude, +srp_phase_amplitude]` の一様乱数を与え、3軸に沿って周期三次スプラインで
位相θを補間します。初期波動関数は ψ = exp(iθ)、密度は全点で1です。
渦は実時間発展中に生成されます。[SRP_aケーステンプレート](../../../ScriptLibrary/RunEnvironment/case_templates/gpe_smoothed_random_phase.yaml)、
[Kobayashi et al., 2021, §§6.3・7.3](https://doi.org/10.1016/j.cpc.2020.107579)

SRP_aは一辺2πの周期箱、128³点、α = 0.05、β = 40、粗格子4³点、位相振幅8πラジアン、
Δt = 1/1024で、8192ステップが終了時刻8に対応します。`random_seed` を指定すると
同一ビルドでMPI分割数によらず同じ場を生成します。各rankが担当するzスラブをホストで一度初期化し、
GPU版は通常のアップロード後に実時間発展へ進みます。

namelistを直接書く場合は `&simulation` の `initial_condition = "smoothed_random_phase"` と
`&gpe` の `use_dimensionless_parameters = .true., alpha = 0.05, beta = 40.0` を指定します。
SRPでは外部ポテンシャルと虚時間発展は既定で無効です。`norm` を明示すると初期密度は
`norm / (lx*ly*lz)` になります。`srp_coarse_points` は各軸の粗格子点数で、
3以上かつ最小の格子辺長（点数）以下を指定できます。

## スラブ分割とペンシル分割

GPEのCPU/MPI版とMPI/cuFFTMp版は、environment設計書の
`parallel.fft_decomposition`で選択します。
既定値は従来互換の`slab`です。

```yaml
parallel:
  use_mpi: true
  use_openmp: false
  use_cuda: false
  fft_decomposition: pencil
```

| 値 | 自動選択profile | FFT実装 |
|---|---|---|
| `slab` | `cpu_mpi_fftw` | zスラブとyスラブ間の`MPI_Alltoallv`、局所FFTW |
| `pencil` | `cpu_mpi_pencil_fftw` | 2DECOMP&FFTの2次元プロセス格子、FFTW |
| `slab` + CUDA | `cuda_mpi_cufftmp` | cuFFTMp組み込みz/yスラブ |
| `pencil` + CUDA | `cuda_mpi_cufftmp_pencil` | cuFFTMp任意分割APIによるzスラブ入力、xペンシル出力 |

CPUペンシルでは、マシンプロファイルの`libraries.decomp2d_root`へ
2DECOMP&FFTのインストール先を指定します。GPUペンシルでは
`use_mpi: true`かつ`use_cuda: true`を指定し、cuFFTMp 11.4.0
（NVIDIA HPC SDK 25.3）以降が必要です。どちらもプロセス格子はrank数から自動決定します。

互換性のため、物理場とSLFはどちらの方式でも従来どおりzスラブで保持します。
ペンシル版はFFT入口・出口だけX/Zペンシルへ再分配するため、既存の再スタートデータと
後処理ツールをそのまま使用できます。この構成では保存配列由来の`nprocs <= nz`制約は残ります。
cuFFTMpペンシル版も実空間とSLFをzスラブのまま保持し、FFT後の波数空間だけを
`p_y × p_z`に分割します。このため既存ケース、再スタート、後処理との互換性を維持します。

## MPI+OpenMPハイブリッド実行

`cpu_mpi_dft`、`cpu_mpi_fftw`、`cpu_mpi_pencil_fftw`はOpenMP対応でビルドされます。同じ実行ファイルのまま、
ケースごとに`solver.use_openmp`を切り替えられるため、ON/OFFのたびに再ビルドする必要はありません。

```yaml
solver:
  use_openmp: true
  mpi_processes: 4
  omp_threads: 4
```

MPIの使用有無と通常のprofileはenvironment設計書から決まり、`case.yaml`には
重ねて記述しません。参照DFTなど特殊profileを使う場合だけ、environment設計書の
`solver.profile`で選択します。

`case.yaml`を編集した後、入力を再生成して実行します。

```powershell
python .\tools\run_case.py --prepare
python .\tools\run_case.py --run
```

Linux（bash）:

```bash
python3 ./tools/run_case.py --prepare
python3 ./tools/run_case.py --run
```

起動時の`# OpenMP compiled=... active=... threads_per_rank=...`で実際の設定を確認できます。
OpenMPは各rank内の局所項、運動エネルギー係数、ARGLE、診断量、初期条件、および
分散FFTを構成する独立な1次元変換に使われます。MPI転置通信はOpenMP並列領域の外で実行されます。

## cuFFTMp版のビルドと実行

cuFFTMp版はLinux専用です。NVIDIA HPC SDK、対応するNVSHMEM、MPI、CMake、
CUDA対応C++コンパイラ、Fortranコンパイラが必要です。計算ノードでは
各rankから同じ`CUDA_VISIBLE_DEVICES`が見えるようにし、1 rankを1 GPUへ割り当てます。

HPC SDKの環境をロードした後、通常は次のように構成します。

```bash
cmake -S . -B build/cufftmp -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DUSE_MPI=ON \
  -DFFT_BACKEND=dft \
  -DFFT_DECOMPOSITION=slab \
  -DGPU_BACKEND=cufftmp \
  -DCUFFTMP_ROOT="$CUFFTMP_HOME" \
  -DNVSHMEM_ROOT="$NVSHMEM_HOME"
cmake --build build/cufftmp --parallel 8
```

HPC SDK 25.3以降のAPIは自動検出されます。古いHPC SDKで自動検出が合わない場合は
`-DCUFFTMP_API=legacy`、新しいAPIを明示する場合は`-DCUFFTMP_API=modern`を追加します。
ペンシル版は`-DFFT_DECOMPOSITION=pencil -DCUFFTMP_API=modern`を指定します。
`cufftMpMakePlanDecomposition`がない環境は構成時に明示的に拒否されます。

スラブ版は2 GPU、ペンシル版は4 GPUの比較テストを用意しています。

```bash
ctest --test-dir build/cufftmp --output-on-failure -R cufftmp
export NVSHMEM_SYMMETRIC_SIZE=8G
mpirun -np 2 build/cufftmp/gp3d_cufftmp tests/cuda_smoke.nml
```

JSON設計書からまとめて実行する場合は、サンプルを計算条件に合わせて編集してから
Linux用ランナーへ渡します。

```bash
python3 tools/run_workflow_linux.py workflow.cufftmp.example.json
```

実空間の波動関数はzスラブで保持されます。順FFT後は、スラブ版ではcuFFTMpの
組み込みyスラブ、ペンシル版ではx方向を連続に保ったy-zペンシルを運動項カーネルが
直接処理します。SLFは従来どおりrank別zスラブとして出力されるため、既存の
再スタート機能とParaView変換ツールを利用できます。

SLFからVTI/PVDへの変換と、ParaViewでの密度・位相・量子渦表示の標準手順は、
[`後処理_ParaView可視化手順書.md`](../../../docs/guides/後処理_ParaView可視化手順書.md)を参照してください。

スパコンでの環境記録、2 GPU検証、1/2/4 GPU比較、Slurm例は
`docs/cufftmp_test_plan.md`にまとめています。
