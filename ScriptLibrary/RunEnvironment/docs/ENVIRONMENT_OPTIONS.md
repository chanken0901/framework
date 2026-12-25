# 実行環境設計書の選択肢一覧

共通設計書はこのカタログからコピー元、保存先、計算機を名前で選びます。以下には旧形式のモデル・ケース選択も含みます。新規ケースは[共通設計書の手順](ENVIRONMENT_V2.md#新規作成とケース編集)を参照してください。

各例で`$framework`を設定するときは、各自のFrameWorkのクローン先のルートで実行します。`--framework-root`でそのクローンをコピー元に指定します。

バージョン2では`select.case`の代わりに`simulation`で計算種類と使用機能を選ぶ。
[新仕様と手順](ENVIRONMENT_V2.md)を参照。以下の`select.case`による選択はバージョン1向け。

> Windows／Linuxのコマンドとパスの対応は[`../../docs/WINDOWS_LINUX_COMMANDS.md`](../../../docs/WINDOWS_LINUX_COMMANDS.md)を参照してください。Linuxでは`linux_gnu_mpi`、`linux_nvhpc`、`linux_hpc_slurm`など、実行機に対応する選択肢を使用します。

更新日 2026-12-07。登録名と実際の設定値は[選択肢カタログ](../environment_options.yaml)を参照してください。

## ケース拡張テンプレート

多成分ケースの選択肢は、共通の`case.template`に加えて、計算に必要なものだけを
`case.extension_templates`へ登録する。

```yaml
case:
  template: ScriptLibrary/RunEnvironment/case_templates/nse_multicomponent_viscous.yaml
  extension_templates:
    multicomponent: ScriptLibrary/RunEnvironment/case_templates/extensions/multicomponent_viscous.yaml
    thermodynamics: ScriptLibrary/RunEnvironment/case_templates/extensions/thermodynamics_thermally_perfect.yaml
    transport: ScriptLibrary/RunEnvironment/case_templates/extensions/transport_mixture_averaged.yaml
```

生成先では各ファイルが`config/<拡張名>.yaml`になり、`case.yaml`から相対パスで
参照される。空の拡張ファイルは生成しない。形式と互換性の詳細は
[`CASE_CONFIGURATION.md`](CASE_CONFIGURATION.md)を参照する。

Stage 5の`nse_multicomponent_reactor`は`multicomponent`、`thermodynamics`、
`chemistry`だけを生成する。格子輸送を行わないため`transport`は生成しない。

Stage 6の`nse_multicomponent_reactive`は`multicomponent`、`thermodynamics`、
`transport`、`chemistry`をすべて生成する。実行環境設計書は
`../legacy/RunEnvironment/environment.nse_multicomponent.reactive.yaml`、solver profileは
`cpu_serial_reactive`である。

Stage 7の`nse_multicomponent_reactive_shock_tube`も4拡張をすべて生成し、
x方向二状態反応流、面別物理境界、時系列出力を追加する。実行環境設計書は
`../legacy/RunEnvironment/environment.nse_multicomponent.reactive_boundaries.yaml`、solver profileは
`cpu_serial_reactive_boundaries`である。

## NSE CUDA

単一GPU版は次の組み合わせで選択します。

```yaml
select:
  model: nse
  execution: release

parallel:
  use_mpi: false
  use_openmp: false
  use_cuda: true
```

`model: nse`とCUDAの並列設定からsolver profile `cuda_single`が自動選択されます。
CPU/MPI版と同じ`environment.nse.yaml`をひな型として使い、`parallel`だけを
切り替えます。

```powershell
$framework = (Get-Location).Path
$tool = "$framework\ScriptLibrary\RunEnvironment"
$design = "$env:USERPROFILE\ResearchRuns\Designs\nse_cuda.yaml"

Copy-Item "$tool\..\legacy\RunEnvironment\environment.nse.yaml" $design
```

Linux（bash）:

```bash
framework="$(pwd -P)"
tool="$framework/ScriptLibrary/RunEnvironment"
design="$HOME/ResearchRuns/Designs/nse_cuda.yaml"
mkdir -p "$(dirname "$design")"
cp "$tool/../legacy/RunEnvironment/environment.nse.yaml" "$design"
```

Linuxではコピー後に`destination`、`select.target`も
Linux用へ変更します。

コピーした設計書を次のように変更します。

```yaml
select:
  model: nse
  execution: release

parallel:
  use_mpi: false
  use_openmp: false
  use_cuda: true
```

```powershell
python "$tool\prepare_environment.py" --framework-root "$framework" $design --dry-run
python "$tool\prepare_environment.py" --framework-root "$framework" $design
```

Linux（bash）:

```bash
python3 "$tool/prepare_environment.py" --framework-root "$framework" "$design" --dry-run
python3 "$tool/prepare_environment.py" --framework-root "$framework" "$design"
```

生成後は`run_case.py --prepare`、`--validate-only`、`--build`、`--run`の順に
実行します。単一GPU版は`keep2`、`keep6`、`weno5z_roe`、KEEP/WENO
`hybrid`、SSPRK3、周期境界、`central6`または`none`の粘性項に対応します。

`environment.nse.yaml`の選択肢はモデル、並列方式、実行先を決めます。対流流束は
生成後の`case.yaml`で`numerics.convective_scheme`に指定します。
`weno5z_roe`は全領域のWENO5-Z/Roe、`hybrid`はKEEPとWENO5-Z/Roeの
センサー混合です。旧`numerics.flux`と`numerics.reconstruction`は使用できません。

`environment.gpe.yaml`または`environment.nse.yaml`では、各項目を値のまとまりを
表すIDで選択できます。
標準候補の正本は`environment_options.yaml`です。この文書は人が確認するための
一覧であり、スクリプトが実際に読むのはYAMLカタログです。

## 一覧表示コマンド

FrameWork内の `ScriptLibrary/RunEnvironment` で実行します。標準ひな型を指定すると標準候補が表示されます。追加カタログのある設計書では、下の `environment.yaml` をその設計書のパスに変更すると追加候補も確認できます。

```powershell
python .\prepare_environment.py .\environment.yaml --list-options
```

```bash
python3 ./prepare_environment.py ./environment.yaml --list-options
```

特定の分類だけを表示できます。

```powershell
python .\prepare_environment.py .\environment.yaml --list-options source
python .\prepare_environment.py .\environment.yaml --list-options model
python .\prepare_environment.py .\environment.yaml --list-options destination
```

```bash
python3 ./prepare_environment.py ./environment.yaml --list-options source
python3 ./prepare_environment.py ./environment.yaml --list-options model
python3 ./prepare_environment.py ./environment.yaml --list-options destination
```

外部ツールで処理するときはJSONで出力できます。

```powershell
python .\prepare_environment.py .\environment.yaml `
  --list-options model --options-format json
```

```bash
python3 ./prepare_environment.py ./environment.yaml \
  --list-options model --options-format json
```

## 標準候補

### source

| ID | 用途 |
|---|---|
| `research_share` | 共通設計書の初期値。管理者が登録した共有のFrameWorkを参照する。配布値は `/mnt/research-share/FrameWork` |
| `framework_relative` | 設計書を`RunEnvironment`直下に置く場合にローカルFrameWorkを相対参照。付属の下位フォルダ内の設計書には階層に合わせた値を設定済み |
| `local_framework` | 標準カタログの既存ローカルパス。各自のクローンを使う場合は`--framework-root`で指定 |
| `mozart_nas` | 標準カタログに登録済みのNASミラー |
| `hpc_mounted_framework` | 標準カタログに記録されたスパコン専用のマウント先を参照 |

### destination

| ID | 用途 |
|---|---|
| `research_share` | 共通設計書の初期値。共有のResearchRunsにモデル別の空き番号（4桁）で生成し、直下の `case_index.csv` に登録 |
| `windows_research_runs` | `${USERPROFILE}/ResearchRuns`へ自動採番で生成し、直下の`case_index.csv`へ登録 |
| `local_generated` | 設計書と同じ場所の`generated`へ生成し、同階層の共通台帳へ登録 |
| `hpc_scratch` | `${SCRATCH}`へ生成し、`${SCRATCH}/case_index.csv`へ登録 |

### model

| ID | 物理モデル |
|---|---|
| `nse` | 圧縮性Navier-Stokes方程式 |
| `gpe` | Gross-Pitaevskii方程式 |

生成時の基準solver profileは`model`と`parallel.use_mpi`、
`parallel.use_cuda`から自動選択されます。NSEでprofileを明示していない環境には、
同じMPI/CUDA方式の互換profileも同梱されます。`run_case.py`は`case.yaml`を読み、
HIT初期条件やPetersen-Livescu forcingに必要なFFT profileへ自動切替します。

| model | MPI | CUDA | FFT分割 | 生成時の基準profile |
|---|---:|---:|---|---|
| `nse` | true | false | - | `cpu_mpi` |
| `nse` | false | true | - | `cuda_single` |
| `gpe` | false | false | - | `cpu_serial_fftw` |
| `gpe` | true | false | `slab` | `cpu_mpi_fftw` |
| `gpe` | true | false | `pencil` | `cpu_mpi_pencil_fftw` |
| `gpe` | false | true | - | `cuda_single` |
| `gpe` | true | true | `slab` | `cuda_mpi_cufftmp` |
| `gpe` | true | true | `pencil` | `cuda_mpi_cufftmp_pencil` |

NSEのCPU逐次など、表にない組合せは生成時にエラーになります。NSEの
`cpu_mpi_2decomp_fftw`は通常は明示不要です。`flow.type: hit`または
`forcing.type: petersen_livescu`を選ぶと自動使用されます。

検証などでprofileを固定し、自動切替を無効にしたい場合だけ明示します。

```yaml
solver:
  profile: cpu_mpi_2decomp_fftw
```

明示したprofileと`parallel`が矛盾する場合もエラーになります。

旧設計書の`nse_cpu_mpi`、`gpe_cpu_mpi_fftw`などの複合model IDは、
互換入力として引き続き読み取れます。その場合は物理モデルと
`solver.profile`へ内部変換されます。新しい設計書では使用しません。

### target

| ID | 用途 |
|---|---|
| `windows_gnu_msmpi` | Windows、GNU Fortran、Microsoft MPI |
| `linux_gnu_mpi` | Linux、GNU Fortran、システムMPI |
| `linux_nvhpc` | Linux、NVIDIA HPC SDK（nvfortran、CUDA時はnvcc） |
| `linux_hpc_slurm` | Linuxスパコン、Slurm |

### case

| ID | 用途 |
|---|---|
| `nse_case` | NSE共通case。流れ場は生成後の`case.yaml`で選択 |
| `gpe_quantum_taylor_green` | GPE量子Taylor-Green渦 |

case候補には対応モデルの条件があります。例えば、
`gpe_quantum_taylor_green`と`model: nse`を同時に選ぶと生成前にエラーになります。

### execution

| ID | ビルド構成 |
|---|---|
| `debug` | Debug |
| `release` | Release |
| `relwithdebinfo` | RelWithDebInfo |

MPI、OpenMP、CUDAの使用可否は選択肢IDではなく、設計書の`parallel`で指定します。
MPIプロセス数とOpenMPスレッド数はここには記述しません。

```yaml
parallel:
  use_mpi: true
  use_openmp: true
  use_cuda: false
  # GPE MPI CPU / MPI cuFFTMp: slab or pencil
  fft_decomposition: slab
```

### scheduler

| ID | 用途 |
|---|---|
| `disabled` | ジョブ投入スクリプトを生成しない |
| `slurm` | 並列数を`sbatch`実行時に指定する汎用Slurmスクリプト |

### archive

| ID | 用途 |
|---|---|
| `none` | アーカイブを作成しない |
| `zip` | ZIPを作成 |
| `gztar` | tar.gzを作成 |

## 並列設定の分担

並列機能の有無と実行時並列数は、次のように分けて管理します。

| 設定キー | 設定場所 | 役割 |
|---|---|---|
| `parallel.use_mpi` | 実行環境設計書 | MPI対応ソースと実行方式を選ぶ |
| `parallel.use_openmp` | 実行環境設計書 | 新規caseのOpenMP初期値を指定する |
| `parallel.use_cuda` | 実行環境設計書 | CUDAバックエンドを選ぶ |
| `parallel.fft_decomposition` | 実行環境設計書 | GPE MPI CPU／MPI cuFFTMpのFFT分割を`slab`または`pencil`から選ぶ |
| `solver.use_openmp` | 生成後の`case.yaml` | OpenMP対応profileでケースごとに有効・無効を切り替える |
| `solver.mpi_processes` | 生成後の`case.yaml` | 実行時のMPIプロセス数を指定する |
| `solver.omp_threads` | 生成後の`case.yaml` | MPIランク当たりのOpenMPスレッド数を指定する |

MPI/CUDAの使用有無または`parallel.fft_decomposition`を変更した場合は、実行環境を再生成してビルドし直します。
`solver.use_openmp`、`solver.mpi_processes`、`solver.omp_threads`だけを変更する場合は、
対応profileの範囲内なら再ビルドは不要です。`solver.use_mpi`、`solver.use_cuda`、
`solver.profile`は新規caseには出力されません。

## 設計書での選択

現行の共通設計書では、場所と計算機を次の登録名で選びます。Windowsでユーザーフォルダに保存するなら `destination` は `windows_research_runs`、`target` は `windows_gnu_msmpi` です。

```yaml
select:
  source: research_share
  destination: research_share
  target: linux_gnu_mpi
```

モデルと初期条件は `model.name` と `models.<モデル>.simulation.scenario` に指定します。下記は旧形式（バージョン1）の記入例です。

```yaml
schema_version: 1
environment_id: gpe_case0001
option_catalogs: []

select:
  source: local_framework
  destination: windows_research_runs
  model: gpe
  target: windows_gnu_msmpi
  case: gpe_quantum_taylor_green
  execution: release
  scheduler: disabled
  archive: none

parallel:
  use_mpi: true
  use_openmp: false
  use_cuda: false
  fft_decomposition: slab
```

候補の一部だけを変更するときは、同名セクションへ上書き値を書きます。
次の例では、生成先と同時コンパイル数だけが選択候補から変更されます。

```yaml
destination:
  root: ~/ResearchRuns/case0042
  case_index: ~/ResearchRuns/case_index.csv

execution:
  parallel_jobs: 16
```

実行時の並列数は、生成された`cases/<case_id>/case.yaml`で指定します。

```yaml
solver:
  mpi_processes: 8
  omp_threads: 2
```

通常は`python .\tools\run_case.py --run`でこの値を使います。一時的な上書きは
`--processes 16 --omp-threads 4`で指定できます。

Slurmではcaseの値ではなく、投入時の資源指定を優先します。

```bash
sbatch --nodes=1 --ntasks-per-node=8 --cpus-per-task=2 submit.slurm
```

`submit.slurm`は`SLURM_NTASKS`と`SLURM_CPUS_PER_TASK`を`run_case.py`へ渡します。

解決順序は「標準カタログ、追加カタログ、`select`、設計書内の上書き、
コマンドライン上書き」です。生成環境には元の`environment.source.yaml`に加えて、
最終値を記録した`environment.resolved.yaml`が保存されます。

## 候補の追加

[追加カタログの例](../../legacy/RunEnvironment/environment_options.local.example.yaml)を参考に、設計書と同じフォルダへ
独自カタログを作ります。

```yaml
schema_version: 1
catalog_id: laboratory_local
allow_override: false

options:
  destination:
    workstation_nvme:
      label: Workstation NVMe
      description: 高速なローカル作業領域
      values:
        root: ~/Runs/gpe_case0001
        case_index: ~/Runs/case_index.csv

  execution:
    release_large_build:
      label: Release large build
      description: 16並列でコンパイルするRelease構成
      values:
        configuration: Release
        parallel_jobs: 16
```

設計書から追加カタログを読み込み、追加したIDを選択します。相対パスは
設計書が置かれたフォルダを基準に解決されます。

```yaml
option_catalogs:
  - environment_options.local.yaml

select:
  destination: workstation_nvme
  execution: release_large_build
```

既存の分類へ新しいIDを追加するだけなら、Pythonコードの変更は不要です。
同じ分類とIDの重複は誤上書きを防ぐためエラーになります。意図的に標準候補を
置き換えるカタログだけ、`allow_override: true`を指定してください。

新しい分類そのものを追加する場合は、生成処理にも意味を持たせる必要があるため、
`environment_options.py`の`OPTION_CATEGORIES`と
`prepare_environment.py`の利用箇所を併せて拡張します。
