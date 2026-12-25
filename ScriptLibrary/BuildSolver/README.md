# NSE・GPE共通ビルドランナー

多成分Stage 8には`cpu_openmp_reactive`と`cpu_mpi_reactive_pencil`を追加した。
後者はy・z方向のペンシル分割とOpenMP併用を提供する。
[設定・実行手順](../../SolverLibrary/NSE/docs/legacy-multicomponent/NSE_MULTICOMPONENT_PARALLEL.md)を参照。

> Windows（PowerShell）とLinux（bash）のコマンド対応は[`../../docs/WINDOWS_LINUX_COMMANDS.md`](../../docs/WINDOWS_LINUX_COMMANDS.md)を参照してください。本書のGit/CMakeオプションは、OS固有のパスを除いて両環境で共通です。

`build.yaml`の`selected_model`でNSEまたはGPEを選び、同じコマンドで検証、CMake設定生成、
ビルド、テスト、実行を行います。SolverLibrary内の各`solver_manifest.yaml`が、使用可能な
ソルバープロファイルとCMake設定を公開します。

Linuxでこの共通ビルドツールを使う場合は、最初にクローン先のルートから
次のコマンドで設定ファイルを作ります。

```bash
cd ./ScriptLibrary/BuildSolver
cp -n ./build.yaml ./build.linux.yaml
```

コピーした `build.linux.yaml` の `machine_profile` と
`build.output_root` を次の値に変更します。既存の `build` ブロック内の他のキーは維持します。

```yaml
machine_profile: machine_profiles/linux_gnu_mpi.yaml
build:
  output_root: ~/SolverLibraryBuild
```

以下のLinuxコマンドはBuildSolverディレクトリから実行します。

### LinuxでNVIDIA HPC SDKを使う場合

`build.linux.yaml` の `machine_profile` を [machine_profiles/linux_nvhpc.yaml](machine_profiles/linux_nvhpc.yaml) にします。
GPUの使用はソルバープロファイルで決まります。NSEの単一GPU版は、使用するSDKを読み込んだ端末で次のようにビルドできます。

```bash
command -v nvfortran nvcc cmake ninja
python3 build_model.py build.linux.yaml --model nse --profile cuda_single --build
```

環境設計書からケースを作る場合は[単一GPUの設定手順](../RunEnvironment/docs/ENVIRONMENT_V2.md#linuxでnvidia-hpc-sdkを使う場合)を使います。
NSE・GPEともLinuxではCUDAのコンパイラ試験をCMakeの標準設定に任せます。
CMake 3.28でも通常のLinux環境では `CMAKE_RANLIB` の手動設定は不要です。
WindowsのGNU FortranとMSVCの組み合わせでは引き続き静的ライブラリで試験します。

## 1. モデルの選択

[`build.yaml`](build.yaml)を編集します。

```yaml
selected_model: nse
```

GPEへ切り替える場合は次のようにします。

```yaml
selected_model: gpe
```

モデルごとのプロファイルは同じ設計書の`models`で指定します。

```yaml
models:
  nse:
    profile: cpu_mpi

  gpe:
    profile: cpu_mpi_dft
```

利用可能なモデルとプロファイルはコマンドでも確認できます。

```powershell
python .\build_model.py .\build.yaml --list-models
python .\build_model.py .\build.yaml --model gpe --list-profiles
```

Linux（bash）:

```bash
python3 ./build_model.py ./build.linux.yaml --list-models
python3 ./build_model.py ./build.linux.yaml --model gpe --list-profiles
```

## 2. 対応プロファイル

### NSE

| profile | 内容 |
|---|---|
| `cpu_mpi` | MPI領域分割とOpenMP局所ループ |
| `cpu_mpi_2decomp_fftw` | MPI/OpenMPと2DECOMP&FFTによるHIT初期化・Forcing |
| `cuda_single` | 単一GPUのKEEP/WENO/ハイブリッド、`central6`粘性項、SSPRK3 |

`RunEnvironment`から生成したCPU/MPI環境では、通常版と2DECOMP&FFT版が
同梱される。`case.yaml`がHIT初期条件またはPetersen-Livescu forcingを使う場合、
`run_case.py`が`cpu_mpi_2decomp_fftw`を自動選択するため、利用者がprofileを
重複指定する必要はない。

CUDA版のビルドとテスト:

```powershell
python .\build_model.py .\build.yaml `
  --model nse --profile cuda_single --test
```

Linux（bash）:

```bash
python3 ./build_model.py ./build.linux.yaml \
  --model nse --profile cuda_single --test
```

### NSE多成分・反応流拡張

`nse_multicomponent`は現行`nse`と別manifest、別実行ファイルで管理します。
Stage 0は状態レイアウトとprovider契約、Stage 1は一定速度場による保存形式の
周期パッシブスカラー移流、Stage 2は共通γの非反応・非粘性多成分Euler方程式、
Stage 3はNASA-7物性による温度・組成依存熱力学、Stage 4は混合平均拡散、
Newton粘性、Fourier熱伝導、Stage 5は断熱・定容0次元反応器の一段不可逆
Arrhenius反応、Stage 6はStrang分割による流体・反応結合、Stage 7は反応衝撃波管、
面別物理境界、時系列出力を検証します。

| プロファイル | 内容 |
|---|---|
| `cpu_serial_foundation` | 1成分極限、熱力学・輸送・反応provider契約 |
| `cpu_serial_passive_scalar` | 一次風上法、SSPRK3、周期パッシブスカラー移流 |
| `cpu_serial_inviscid` | 共通γ理想気体、Rusanov流束、非粘性多成分Sod問題 |
| `cpu_serial_thermally_perfect` | NASA-7熱力学、温度反転、温度・組成依存の混合比熱比 |
| `cpu_serial_viscous` | 混合平均species拡散、Newton粘性、Fourier熱伝導 |
| `cpu_serial_reactor` | NASA-7生成エネルギー、一段Arrhenius反応、SSPRK3均質反応器 |
| `cpu_serial_reactive` | Stage 4流体輸送とStage 5化学反応のStrang分割結合 |
| `cpu_serial_reactive_boundaries` | 反応衝撃波管、面別周期・鏡像・Dirichlet・無反射境界、時系列出力 |

```powershell
python .\build_model.py .\build.yaml `
  --model nse_multicomponent `
  --profile cpu_serial_foundation `
  --validate-only
```

```bash
python3 ./build_model.py ./build.linux.yaml \
  --model nse_multicomponent \
  --profile cpu_serial_foundation \
  --validate-only
```

Stage 1のビルドと回帰試験:

```powershell
python .\build_model.py .\build.yaml `
  --model nse_multicomponent `
  --profile cpu_serial_passive_scalar `
  --test
```

```bash
python3 ./build_model.py ./build.linux.yaml \
  --model nse_multicomponent \
  --profile cpu_serial_passive_scalar \
  --test
```

Stage 2のビルドと回帰試験:

```powershell
python .\build_model.py .\build.yaml `
  --model nse_multicomponent `
  --profile cpu_serial_inviscid `
  --test
```

```bash
python3 ./build_model.py ./build.linux.yaml \
  --model nse_multicomponent \
  --profile cpu_serial_inviscid \
  --test
```

Stage 3のビルドと回帰試験:

```powershell
python .\build_model.py .\build.yaml `
  --model nse_multicomponent `
  --profile cpu_serial_thermally_perfect `
  --test
```

```bash
python3 ./build_model.py ./build.linux.yaml \
  --model nse_multicomponent \
  --profile cpu_serial_thermally_perfect \
  --test
```

Stage 4のビルドと回帰試験:

```powershell
python .\build_model.py .\build.yaml `
  --model nse_multicomponent `
  --profile cpu_serial_viscous `
  --test
```

```bash
python3 ./build_model.py ./build.linux.yaml \
  --model nse_multicomponent \
  --profile cpu_serial_viscous \
  --test
```

Stage 5のビルドと回帰試験:

```powershell
python .\build_model.py .\build.yaml `
  --model nse_multicomponent `
  --profile cpu_serial_reactor `
  --test
```

```bash
python3 ./build_model.py ./build.linux.yaml \
  --model nse_multicomponent \
  --profile cpu_serial_reactor \
  --test
```

Stage 6のビルドと回帰試験:

```powershell
python .\build_model.py .\build.yaml `
  --model nse_multicomponent `
  --profile cpu_serial_reactive `
  --test
```

```bash
python3 ./build_model.py ./build.linux.yaml \
  --model nse_multicomponent \
  --profile cpu_serial_reactive \
  --test
```

Stage 7のビルドと回帰試験:

```powershell
python .\build_model.py .\build.yaml `
  --model nse_multicomponent `
  --profile cpu_serial_reactive_boundaries `
  --test
```

```bash
python3 ./build_model.py ./build.linux.yaml \
  --model nse_multicomponent \
  --profile cpu_serial_reactive_boundaries \
  --test
```

### GPE

| プロファイル | 内容 |
|---|---|
| `cpu_serial_dft` | 検証用DFTによるCPU逐次実行 |
| `cpu_serial_fftw` | FFTWによるCPU逐次実行 |
| `cpu_mpi_dft` | MPI分散FFTと局所DFT |
| `cpu_mpi_fftw` | MPI分散FFTと局所FFTW |
| `cpu_mpi_pencil_fftw` | 2DECOMP&FFTによるMPIペンシル分割FFT |
| `cuda_single` | 単一GPUのCUDA・cuFFT |
| `cuda_mpi_cufftmp` | 1ランク1GPUのMPI・cuFFTMp |
| `cuda_mpi_cufftmp_pencil` | 1ランク1GPUのMPI・cuFFTMpペンシル分割 |

## 3. ビルド

FrameWorkのクローン先のルートで端末を開き、BuildSolverへ移動します。

```powershell
Set-Location -LiteralPath .\ScriptLibrary\BuildSolver
```

Linux（bash）:

```bash
cd ./ScriptLibrary/BuildSolver
```

所属先で指定されたNASは同期ミラーとして扱い、BuildSolverの直接実行場所には
しません。通常の計算では、RunEnvironmentで生成した外部実行環境内の
`ScriptLibrary\BuildSolver`を`run_case.py`から呼び出します。

設計書の検証だけを行います。

```powershell
python .\build_model.py .\build.yaml --validate-only
```

```bash
python3 ./build_model.py ./build.linux.yaml --validate-only
```

検証、CMake configure、buildをまとめて実行します。

```powershell
python .\build_model.py .\build.yaml
```

```bash
python3 ./build_model.py ./build.linux.yaml
```

コマンドラインで一時的にモデルとプロファイルを変更することもできます。

```powershell
python .\build_model.py .\build.yaml `
  --model gpe `
  --profile cpu_mpi_dft `
  --build
```

```bash
python3 ./build_model.py ./build.linux.yaml \
  --model gpe \
  --profile cpu_mpi_dft \
  --build
```

生成物は既定で次に置かれます。NASへオブジェクトファイルは作りません。

```text
%LOCALAPPDATA%\SolverLibraryBuild\nse-cpu_mpi-release
%LOCALAPPDATA%\SolverLibraryBuild\gpe-cpu_mpi_dft-release
```

## 4. 実行

既存の実行ファイルを再ビルドせずに起動する場合は、`--build`を付けず
`--run`だけを指定します。`--run`ではCMake configure、build、Visual Studio
ビルド環境の初期化を行いません。
以下の`$caseDir`（PowerShell）または`$case_dir`（bash）には、入力ファイルがあるケースの絶対パスを設定します。

```powershell
python .\build_model.py .\build.yaml `
  --model gpe --profile cuda_single --run `
  --input-file "$caseDir\input.nml"
```

```bash
python3 ./build_model.py ./build.linux.yaml \
  --model gpe --profile cuda_single --run \
  --input-file "$case_dir/input.nml"
```

### NSE

```powershell
python .\build_model.py .\build.yaml `
  --model nse --build --run `
  --input-file "$caseDir\input.dat" `
  --processes 4 --omp-threads 8
```

```bash
python3 ./build_model.py ./build.linux.yaml \
  --model nse --build --run \
  --input-file "$case_dir/input.dat" \
  --processes 4 --omp-threads 8
```

NSEは入力を実行ディレクトリの`input.dat`として読みます。ランナーがローカルの
`build/run/input.dat`へ配置してから`mpiexec`を起動します。

### GPE逐次

```powershell
python .\build_model.py .\build.yaml `
  --model gpe --profile cpu_serial_dft `
  --build --run `
  --input-file "$caseDir\input.nml"
```

```bash
python3 ./build_model.py ./build.linux.yaml \
  --model gpe --profile cpu_serial_dft \
  --build --run \
  --input-file "$case_dir/input.nml"
```

### GPE MPI

```powershell
python .\build_model.py .\build.yaml `
  --model gpe --profile cpu_mpi_dft `
  --build --run `
  --input-file "$caseDir\input.nml" `
  --processes 4
```

```bash
python3 ./build_model.py ./build.linux.yaml \
  --model gpe --profile cpu_mpi_dft \
  --build --run \
  --input-file "$case_dir/input.nml" \
  --processes 4
```

入力パスを設計書へ保存する場合は、モデルごとの`input_file`へ記述します。相対パスの基準は設計書のあるフォルダです。

```yaml
models:
  gpe:
    profile: cpu_mpi_dft
    input_file: cases/gpe001/input.nml
```

## 5. FFTW・CUDA・cuFFTMp

外部ライブラリの場所は使うマシンプロファイルの`libraries`へ記述します。
次のWindows例では、山括弧内を各ライブラリの実際の絶対パスに置き換えます。YAMLでは区切り文字に`/`を使います。

```yaml
libraries:
  fftw_root: "<FFTWの導入先>"
  decomp2d_root: "<2DECOMP&FFTの導入先>"
  cuda_compiler: "<CUDA Toolkitの導入先>/bin/nvcc.exe"
  cuda_toolkit_root: "<CUDA Toolkitの導入先>"
  cuda_architectures: 86
```

cuFFTMpはLinux用マシンプロファイルへ次を設定します。山括弧内を各ライブラリの実際の絶対パスに置き換えます。

```yaml
libraries:
  cufftmp_root: "<cuFFTMpのライブラリディレクトリ>"
  nvshmem_root: "<NVSHMEMのライブラリディレクトリ>"
  cufftmp_api: auto
```

`cuda_mpi_cufftmp_pencil`は`cufftMpMakePlanDecomposition`を使用するため、
cuFFTMp 11.4.0（NVIDIA HPC SDK 25.3）以降が必要です。

Windowsの`cuda_single`では、ランナーがVisual Studio x64 C++環境を検出してから
CMakeを起動します。`cuda_mpi_cufftmp`はWindowsでは明示的に拒否されます。

## 6. Debug・テスト

```powershell
python .\build_model.py .\build.yaml `
  --model gpe --profile cpu_serial_dft `
  --configuration Debug --build
```

```bash
python3 ./build_model.py ./build.linux.yaml \
  --model gpe --profile cpu_serial_dft \
  --configuration Debug --build
```

CTestを含めて実行します。

```powershell
python .\build_model.py .\build.yaml `
  --model gpe --profile cpu_serial_dft `
  --test
```

```bash
python3 ./build_model.py ./build.linux.yaml \
  --model gpe --profile cpu_serial_dft \
  --test
```

`--dry-run`ではファイル生成や外部コマンド実行を行わず、予定された処理だけを表示します。

## 7. 設定ファイルの役割

| ファイル | 変更する場面 |
|---|---|
| `build.yaml` | モデル、プロファイル、Debug・Release、実行ランク数 |
| `model_catalog.yaml` | 新しい物理モデルをSolverLibraryへ登録するとき |
| `machine_profiles/*.yaml` | 計算機、コンパイラ、MPI、FFTW、CUDAを変更するとき |
| `SolverLibrary/*/solver_manifest.yaml` | ソルバー構成やバックエンドを追加するとき |
| NSE/GPEの入力ファイル | 格子、時間刻み、初期条件、物理パラメータを変更するとき |

ビルド設計と物理条件を分離するため、流れ場や原子種などの条件を`build.yaml`へは
記述しません。

### 条件付きFortran依存関係

Fortranソースの`#if`、`#ifdef`、`#ifndef`で有効になる`use`文がある場合は、
そのプロファイルでCMakeが定義するマクロを`solver_manifest.yaml`にも登録します。

```yaml
profiles:
  cuda_mpi_cufftmp:
    fortran_preprocessor_defines:
      - NSE_INIT_CUFFTMP
```

依存関係検査はこの一覧に従って有効な分岐だけを解析します。値はCMakeの
`target_compile_definitions`と一致させてください。未指定のプロファイルでは
マクロなしとして検査します。

## 8. 再現性情報

各ビルドディレクトリの`generated`へ次を保存します。

- `InitialCache.cmake`: YAMLから生成したCMake初期キャッシュ
- `resolved_build.json`: 選択モデル、プロファイル、コンポーネント、各設計書のSHA-256

生成ファイルを直接編集せず、YAMLまたはソルバーマニフェストを更新して再生成します。
