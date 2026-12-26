# GPEとNSEの共通設計書 バージョン2

更新日 2026-12-07

新規の実行環境は、共通の[environment.yaml](../environment.yaml)をコピーして作ります。設計書内の`model.name`に`nse`または`gpe`を指定します。WindowsとLinuxでも同じひな型を使い、`target.machine_profile` に機材設定ファイルのパスを書きます。

## 新規作成とケース編集

### モデルの選択と条件の編集

`model.name`を書き換えると、同じ設計書にある該当モデルの設定を選びます。ひな型はNSEのTaylor–Green渦とGPEの量子Taylor–Green渦を収録しています。

```yaml
model:
  name: gpe
```

| 編集する項目 | 役割 |
| --- | --- |
| `model.name` | `nse` または `gpe` を選ぶ |
| `source.framework_root` | コピー元のFrameWorkフォルダのパス |
| `destination.root`・`destination.case_index` | 実行環境の置き場と、ケース台帳CSVのパス |
| `destination.auto_case_number`・`destination.directory_name` | 自動採番の有無と、指定する場合のフォルダ名 |
| `target.machine_profile` | FrameWorkルートを基準にした機材設定ファイルのパス |
| `parallel` | MPI、OpenMP、CUDAの選択。必要に応じてGPEのFFT分割方式も指定する |
| `models.nse.simulation` ／ `models.gpe.simulation` | モデルごとの計算の種類。GPEの例は量子Taylor–Green渦 |

コピーした設計書の `source.framework_root` に実際のFrameWorkの絶対パスを書き、`destination.root` と `destination.case_index` に保存する場所を指定します。`source.framework_root` と `destination` に相対パスを書く場合、設計書の位置が基準です。`target.machine_profile` の相対パスはFrameWorkルートが基準です。実際の計算結果の保存先は生成後の `case.yaml` の `output.directory` で決めます。

共通のケース情報は最上位の `case` に記入できます。選んだモデルの `models.<モデル>.case` に同じ項目がある場合はそちらが優先されます。`simulation` にも同じ優先順位を使います。

### NSEのHITでPopeとハイブリッド流束を使う場合

新規のケースは、`environment.yaml` の `model.name` を `nse` にし、既存の `models.nse.simulation` に次の項目を設定します。

```yaml
models:
  nse:
    simulation:
      scenario: hit
      hit_spectrum: pope
      convection: hybrid_keep6_weno5z
```

生成したケースでは、Popeの積分長さは `flow.hit.spectrum.pope.integral_length`、流束の切替条件は `numerics.hybrid` で調整します。すでにあるHITケースで方式を変える場合は `case.yaml` の `flow.hit.spectrum.type` を `pope`、`numerics.convective_scheme` を `hybrid` に設定し、生成環境のルートで `python tools/run_case.py --prepare` を実行します。旧ケースに `pope` 欄がなければ `spectrum` の下に `pope` と正の `integral_length` を追加します。センサーの記入例は[ケース設定の仕様](CASE_CONFIGURATION.md#4-編集と入力再生成)を参照してください。

### GPEの平滑ランダム位相初期条件（SRP）

`model.name: gpe` と `models.gpe.simulation.scenario: smoothed_random_phase` を選ぶと、論文のベンチマーク SRP_a のケースを生成します。`models.gpe.case.label` と `description` も研究用の名前に更新できます。初期密度は一様で、ランダム位相を与えた波動関数から直接実時間発展を始めます。波動関数の初期化時には渦がなく、発展の途中で渦が生成されます。[Kobayashi ほか、掲載版 §6.3・§7.3](https://doi.org/10.1016/j.cpc.2020.107579)

このケースには周期領域 `[0, 2π)³`、128³ 格子、`alpha = 0.05`、`beta = 40`、時間刻み `1/1024`、8192ステップが設定されています。`physics.gpe.srp_coarse_points` は各軸の粗格子点数（4）、`srp_phase_amplitude` は粗格子位相の一様分布 `[-K, K]` の振幅（`K = 8π` rad）です。`random_seed` を変えると別の初期場を生成できます。テンプレートの乱数種は再現用に選んだ値です。[SRP_a ケース](../case_templates/gpe_smoothed_random_phase.yaml)

### Linuxの場合

既定の [linux_gnu_mpi](../../BuildSolver/machine_profiles/linux_gnu_mpi.yaml) は、LinuxでGNU FortranとシステムMPIを使う設定です。MPIを使うGPEの標準構成にはFFTWも用意します。[ソフトウェア導入手順](../../../docs/guides/開発環境_構築・ソフトウェア導入手順書.md)を確認してください。

FrameWorkルートで実行します。`designs` は書き込み可能な設計書置き場に変更してください。

```bash
designs="/mnt/research-share/ResearchRuns/Designs"
mkdir -p "$designs"
cp -i ScriptLibrary/RunEnvironment/environment.yaml "$designs/environment.yaml"
nano "$designs/environment.yaml"
python3 ScriptLibrary/RunEnvironment/prepare_environment.py "$designs/environment.yaml" --dry-run
```

### LinuxでNVIDIA HPC SDKを使う場合

NSE・GPEを単一GPUで動かす例です。作業用の `environment.yaml` の既存の2か所を編集します。モデルや計算条件はそのまま残します。

```yaml
parallel:
  use_mpi: false
  use_openmp: false
  use_cuda: true
  fft_decomposition: slab

target:
  machine_profile: ScriptLibrary/BuildSolver/machine_profiles/linux_nvhpc.yaml
```

[Linux用NVHPCプロファイル](../../BuildSolver/machine_profiles/linux_nvhpc.yaml)は、Fortranに `nvfortran`、CUDAに `nvcc` を使います。
実行機の方法でNVIDIA HPC SDKを読み込んでから、同じ端末で以下を確認します。単一GPUではMPIの起動コマンドは使いません。

```bash
command -v nvfortran nvcc cmake ninja
nvfortran --version
nvcc --version
cmake --version
```

複数のCUDAがある場合は `nvcc` とライブラリの版をそろえます。必要な場合だけ、機材設定ファイルの
`libraries.cuda_compiler` と `libraries.cuda_toolkit_root` にそれぞれ実行ファイルとToolkitの絶対パスを指定します。
`libraries.cuda_architectures` は空欄ならコンパイラの既定値です。MPIを併用する場合は同じFortranコンパイラ向けのMPIも読み込みます。

既に生成した実行環境にはソルバーのコピーが入っています。FrameWorkを更新した後に[同じ番号で再生成する](#同じ番号で再生成する)の
`--update` を使い、更新先で `python3 tools/run_case.py --build` を実行してください。
`config/machine.yaml` は選んだプロファイルで更新されるため、実行機固有の設定は先にプロファイルへ反映しておきます。

### Windowsの場合

`target.machine_profile` に `ScriptLibrary/BuildSolver/machine_profiles/windows_gnu_msmpi.yaml` を書きます。ホーム下に生成する場合は `destination.root` に `~/ResearchRuns`、`destination.case_index` に `~/ResearchRuns/case_index.csv` を書きます。以下のコマンドは `--framework-root "$PWD"` で現在のクローンをコピー元にします。管理者は [Windowsのプロファイル](../../BuildSolver/machine_profiles/windows_gnu_msmpi.yaml)にあるコンパイラ・MS-MPI・FFTWのパスを実機に合わせます。

```powershell
$designs = Join-Path $env:USERPROFILE 'ResearchRuns\Designs'
New-Item -ItemType Directory -Path $designs -Force | Out-Null
$design = Join-Path $designs 'environment.yaml'
Copy-Item .\ScriptLibrary\RunEnvironment\environment.yaml $design -Confirm
notepad $design
python .\ScriptLibrary\RunEnvironment\prepare_environment.py $design --framework-root "$PWD" --dry-run
```

### 生成と実行

ドライランに表示されるモデル、コピー元、実行環境の保存先を確認し、末尾の `--dry-run` を外して生成します。生成先の実行環境フォルダに移動し、`cases/<case_id>/case.yaml` を開きます。番号は生成ログに表示されます。

| 編集するファイル | 記入する内容 |
| --- | --- |
| `environment.yaml` | モデル、計算の種類、並列方式。コピー元・機材設定ファイル・保存先のパス |
| 生成された `case.yaml` | 格子数・領域・時間刻み・物性などの具体的な計算条件、および計算結果の保存先 |

`case.yaml` の `__REQUIRED__` をすべて埋めます。GPEの量子Taylor–Green渦では各方向の格子数と範囲、`time.dt`、`time.t_max`、`time.nsteps` を指定します。SRP_aのケースではこれらは設定済みです。NSEで必要な項目は指定した計算の種類によって異なります。SLFと `meta.json` を実行環境とは別の場所に保存する場合は、同じ `case.yaml` の `output.directory` にケース専用の絶対パスを書きます。台帳に同じパスを記録する場合は `storage.raw_data_location` にも記入します。

入力値を埋めたら、実行環境のルートでソルバー入力を作り、検証・ビルド・実行を行います。

Linux（bash）

```bash
python3 tools/run_case.py --prepare
python3 tools/run_case.py --validate-only
python3 tools/run_case.py --build
python3 tools/run_case.py --run
```

Windows（PowerShell）

```powershell
python .\tools\run_case.py --prepare
python .\tools\run_case.py --validate-only
python .\tools\run_case.py --build
python .\tools\run_case.py --run
```

### NSEで揺らぎを使う場合

設計書では `models.nse.simulation.fluctuating_hydrodynamics: true` にします。平面噴流では `reference: temporal_planar_jet` で基準量を自動換算します。それ以外は生成時に `config/fluctuating_hydrodynamics.yaml` の `config.reference` に、基準密度 `density` 1.225 kg/m³、基準長さ `length` 1.0e-5 m、比気体定数 `gas_constant` 287.05 J/(kg·K) が入ります。対象に合わせて変更します。通常のNSEでは不要です。入力生成時に無次元の強度を自動計算します。[揺らぎの仕様](../../../SolverLibrary/NSE/docs/physics/NSE_FLUCTUATING_HYDRODYNAMICS.md)を参照してください。

## NSEの計算種類と制約

この表の項目は `models.nse.simulation` に記入します。

| simulationの項目 | 選択肢・省略時の動作 |
|---|---|
| `scenario`（必須） | `taylor_green`, `hit`, `uniform_flow`, `uniform_rest`（一様静止流体）, `temporal_planar_jet`（時間発展型平面噴流）, `imported_turbulence`, `shock_turbulence_interaction`, `shock_tube_turbulence_interaction` |
| `grid` | `uniform`（通常の既定）, `sinh`, `atanh`（平面噴流では必須） |
| `hit_spectrum`（`scenario: hit` のみ） | 初期エネルギースペクトルは `johnsen`（既定）または `pope`。生成後は `flow.hit.spectrum.type` で切り替えられる。 |
| `nrbc_formulation`（`scenario: temporal_planar_jet` のみ） | y 両端の無反射境界は `delgado_dejoan_2008`（新規生成の既定）または `characteristic_relaxation`。 |
| `viscosity` | `inviscid`, `constant`, `sutherland`（既定） |
| `convection` | `keep2`, `keep6`, `weno5z_roe`, `hybrid_keep6_weno5z`。省略時は衝撃波系でhybrid、それ以外でkeep6 |
| `forcing` | `none`（既定）, `petersen_livescu`, `watanabe2021` |
| `fluctuating_hydrodynamics` | `false`（既定）, `true` |
| `noise_enabled`（揺らぎ拡張有効時のみ） | `true`（省略時）、`false`（輸送項を保ち確率項を止める） |

平面噴流は[設計書の例](../environment.temporal_planar_jet.yaml)を使う。
`grid: atanh`、`viscosity: sutherland`、`forcing: none` を指定する。
比較する2例とも `fluctuating_hydrodynamics: true` とし、`noise_enabled` を
`false` と `true` に切り替えて別々に生成する。[初期条件と検証方法](../../../SolverLibrary/NSE/docs/physics/NSE_TEMPORAL_PLANAR_JET.md)も参照。

| `nrbc_formulation` | `case.yaml` の `boundary.non_reflecting` の係数 | 両端のスポンジ層（幅・強さ） | 揺らぎ拡張の y 両端 |
|---|---|---|---|
| `delgado_dejoan_2008` | `delta_r: 0.4` | 無効（0・0） | `thermal_reservoir` |
| `characteristic_relaxation` | `relaxation_strength: 0.1`、`length_scale: auto` | 有効（8・0.2） | `no_external_noise` |

上の表は新規生成時の設定。既存ケースに `--update` を使うと境界条件と拡張設定が保持される。
既存ケースの方式変更は[平面噴流の無反射境界](CASE_CONFIGURATION.md#平面噴流の無反射境界)を参照。

衝撃波系はWENOまたはhybridを選ぶ。sinh格子はTGV・一様流に限定する。
外力は一様・周期条件に限定する。Watanabe外力は本生成方式ではKEEP6系と粘性を
必要とし、揺らぎと併用できない。揺らぎは`sutherland`または`constant`を選び、平面噴流（sutherlandのみ）・TGV・HIT・
一様流に使用できる。`sutherland`では局所温度から粘性係数・熱伝導係数を計算し、決定論的な輸送と熱雑音の振幅に使う。粘性離散化はKEEP6系でCENTRAL6、それ以外はFV2を初期値とする。
揺らぎでは対応するCENTRAL6指定を使用する。詳細な実行条件は入力生成時にも検証する。

保存乱流を取り込む計算では、既存仕様どおり物性・Re・Mach等を元データから継承する。
元データの粘性モデル・物性も目的に合うことを確認する。

## カタログを使う既存の設計書

カタログを使って作成済みのv1・v2設計書も、同じ生成コマンドに渡せます。旧形式で使うIDの役割は次のとおりです。

| 編集する項目 | 決めること | Linuxでの例 |
| --- | --- | --- |
| `select.target` | どの環境でビルド・実行するか | `linux_gnu_mpi` はLinuxでgfortranとシステムMPIを使う設定 |
| `select.source` | コピー元を選ぶためのID | `framework_relative` を選び、コピー元のパスをコマンドの `--framework-root` で指定 |
| `select.destination` | 保存先の初期設定を選ぶID | `local_generated` を選び、下の `destination` で保存先を上書き |
| 最上位の `destination.root` | 実行環境を作る親フォルダ | 共有の `ResearchRuns` の絶対パス |
| 最上位の `destination.auto_case_number` | `nse_case0047` のように空き番号を付けるか | `true` |
| 最上位の `destination.directory_name` | `root` の下に作るフォルダ名を指定する | `hit_pope_trial` |
| `parallel` | MPI、OpenMP、CUDAの有効・無効 | CPUでMPIを使うなら `use_mpi: true` と `use_cuda: false` |
| `simulation.scenario` | どの計算をするか | `hit` は等方性乱流、`taylor_green` はTaylor–Green渦 |

### generated フォルダができたとき

`select.destination: local_generated` の初期値は、設計書があるフォルダからの相対パス `generated/gpe_case0001` です。
最上位の `destination.root` と `auto_case_number: true` を設定して、共有フォルダ直下で番号を付けます。
YAMLファイル名の `nse_case0047.yaml` は設計書の名前です。生成先の番号は、保存先にある実行環境やアーカイブを調べて最初の空き番号を選びます。
`destination.directory_name` を指定した場合は `destination.root` の下にその名前で生成します。ケースを新規に作成するときは、`case.id` が指定されていなければ同じ名前をケースIDとして使います。既存の名前付き環境は、同じ設計書に `--update` を指定して更新できます。
`--output` を付けた場合は指定パスが生成先になり、自動採番が無効になります。
生成前に `--dry-run` の `destination` と `case` を確認します。

## 同じ番号で再生成する

生成対象での計算・ファイル編集を終了してから、FrameWorkルートで実行します。Linuxの例では上で指定した `$designs/environment.yaml` を使います。ケース番号は実際の番号に変更してください。
自動採番の環境には対象の`--case-id`が必要。新しい番号は割り当てない。

### 設定を保持して環境だけ更新

```powershell
python ScriptLibrary/RunEnvironment/prepare_environment.py "$design" --framework-root "$PWD" --update --case-id case0044 --dry-run
python ScriptLibrary/RunEnvironment/prepare_environment.py "$design" --framework-root "$PWD" --update --case-id case0044
```

Linux（bash）

```bash
python3 ScriptLibrary/RunEnvironment/prepare_environment.py "$designs/environment.yaml" --update --case-id case0044 --dry-run
python3 ScriptLibrary/RunEnvironment/prepare_environment.py "$designs/environment.yaml" --update --case-id case0044
```

- `cases/`内の設定、拡張、入力データ、結果、notesを保持する。
- 環境直下の独自データ・結果フォルダ、独自configも保持する。
- ソルバー、ツール、templates、machine設定、実行環境の管理ファイルは再生成する。
  `SolverLibrary/`・`ScriptLibrary/`・`tools/`内の独自変更や`build/`は新環境へ移さず、退避側に残る。
- 旧inputとresolved_caseは再利用しない。設定が完成していれば入力を再生成・検証し、
  `__REQUIRED__`を含むケースは編集途中として更新できる。
- 更新するケースの`docs/`を再作成し、旧docsは`docs.previous-<識別子>/`にも保持する。
- 既存ケースの設定を保持し、その設定に対応するプロファイルを検証する。
  モデルを変更する場合は更新モードを使えない。

外部データへの絶対パスはそのまま保持する。大きな結果も一時環境へコピーするため、
更新時には旧環境と新環境の両方を置ける空き容量が必要になる。

### ケースも選び直して作り直す

```powershell
python ScriptLibrary/RunEnvironment/prepare_environment.py "$design" --framework-root "$PWD" --replace --case-id case0044 --dry-run
python ScriptLibrary/RunEnvironment/prepare_environment.py "$design" --framework-root "$PWD" --replace --case-id case0044
```

Linux（bash）

```bash
python3 ScriptLibrary/RunEnvironment/prepare_environment.py "$designs/environment.yaml" --replace --case-id case0044 --dry-run
python3 ScriptLibrary/RunEnvironment/prepare_environment.py "$designs/environment.yaml" --replace --case-id case0044
```

選んだモデルと計算の種類から新しい `case.yaml` を作ります。旧設定・データ・結果は新環境へ
コピーせず、フォルダ全体を退避する。必要な数値・データだけ退避側から取り込む。
従来の`--overwrite`は`--replace`の互換名で、旧環境を削除する動作ではなくなった。
各モードを同時指定することはできない。

### 退避と失敗時の扱い

新環境を同じ親フォルダ内の一時領域で作成し、成功してから旧環境を
`.environment-backups/<環境名>-<UTC日時>-<識別子>/`へ退避して切り替える。
退避先は共通台帳の再構築対象から外れる。退避フォルダは自動削除しない。

生成・検証に失敗した場合は旧環境をそのまま残す。切り替えのrenameに失敗した場合は
旧環境の名前を復元する。プロセス強制終了・電源断を跨ぐ自動復旧は行わない。
台帳同期が失敗した場合は生成環境を保持して警告を出し、次の実行時に同期する。
アーカイブ生成など、切り替え後の処理で失敗しても旧環境の退避先は残る。

`--dry-run`は計画表示のみで、コピー・退避・置換を行わない。全入力データの検証や
コンパイル成功を保証するものではない。生成済みを示すマーカーのないフォルダへの
置換は拒否する。`--output`で出力先を直接指定した場合は`--case-id`を併用しない。
