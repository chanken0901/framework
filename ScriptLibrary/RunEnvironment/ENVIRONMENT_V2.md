# GPEとNSEの共通設計書 バージョン2

更新日 2026-11-27

新規の実行環境は、共通の[environment.yaml](environment.yaml)をコピーして作ります。設計書内の`model.name`に`nse`または`gpe`を指定します。WindowsとLinuxでも同じひな型を使い、計算機に合わせて`target.machine`を編集します。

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
| `source.framework_root` | ソースのコピー元となるFrameWorkフォルダ |
| `destination.root` | 実行環境を置く親フォルダ。`auto_case_number: true` で `nse_caseNNNN` または `gpe_caseNNNN` を作る |
| `destination.case_index` | 共通ケース台帳のCSVファイル |
| `target.machine` | コンパイラ、MPIランチャー、ビルドツールの設定 |
| `parallel` | MPI、OpenMP、CUDAの選択。必要に応じてGPEのFFT分割方式も指定する |
| `models.nse.simulation` ／ `models.gpe.simulation` | モデルごとの計算の種類。GPEの例は量子Taylor–Green渦 |

保存先のパス例は、使う計算機からアクセスできる実際のパスに変更します。`source.framework_root` と `destination.root` の相対パスは設計書の場所を基準に解決します。`destination.root` は実行環境の置き場です。計算結果の置き場は生成後のケースで指定します。

共通のケース情報は最上位の `case` に記入できます。選んだモデルの `models.<モデル>.case` に同じ項目がある場合はそちらが優先されます。`simulation` にも同じ優先順位を使います。

### Linuxの場合

ひな型の `target.machine` は、LinuxでGNU FortranとシステムMPIを使う設定です。MPIを使うGPEの標準構成にはFFTWも用意します。[ソフトウェア導入手順](../../docs/guides/開発環境_構築・ソフトウェア導入手順書.md)を確認してください。

FrameWorkルートで実行します。`designs` は書き込み可能な設計書置き場に変更してください。

```bash
designs="/mnt/research-share/ResearchRuns/Designs"
mkdir -p "$designs"
cp -i ScriptLibrary/RunEnvironment/environment.yaml "$designs/environment.yaml"
nano "$designs/environment.yaml"
python3 ScriptLibrary/RunEnvironment/prepare_environment.py "$designs/environment.yaml" --dry-run
```

### Windowsの場合

同じひな型をコピーし、パスをWindowsの実際の場所に変更します。Ninja・gfortran・Microsoft MPIでビルドする例では、`target.machine` の `platform` を `windows`、`profile_id` を `windows_gnu_msmpi`、`compiler.fortran` を使用する `gfortran.exe` のパスに設定します。`mpi.provider` は `MSMPI`、`mpi.root` はMS-MPI SDKのパスです。GPEのFFTWを使う場合は `libraries.fftw_root` にインストール先を記入します。[ソフトウェア導入手順](../../docs/guides/開発環境_構築・ソフトウェア導入手順書.md)を参照してください。

```powershell
$designs = Join-Path $env:USERPROFILE 'ResearchRuns\Designs'
New-Item -ItemType Directory -Path $designs -Force | Out-Null
$design = Join-Path $designs 'environment.yaml'
Copy-Item .\ScriptLibrary\RunEnvironment\environment.yaml $design -Confirm
notepad $design
python .\ScriptLibrary\RunEnvironment\prepare_environment.py $design --dry-run
```

### 生成と実行

ドライランに表示されるモデル、コピー元、実行環境の保存先を確認し、末尾の `--dry-run` を外して生成します。生成先の実行環境フォルダに移動し、`cases/<case_id>/case.yaml` を開きます。番号は生成ログに表示されます。

| 編集するファイル | 記入する内容 |
| --- | --- |
| `environment.yaml` | モデルと計算の種類、ソース、実行環境の生成先、並列方式、ビルド環境 |
| 生成された `case.yaml` | 格子数・領域・時間刻み・物性などの具体的な計算条件、および計算結果の保存先 |

`case.yaml` の `__REQUIRED__` をすべて埋めます。GPEでは各方向の格子数と範囲、`time.dt`、`time.t_max`、`time.nsteps` を指定します。NSEで必要な項目は指定した計算の種類によって異なります。SLFと `meta.json` を実行環境とは別の場所に保存する場合は、同じ `case.yaml` の `output.directory` にケース専用の絶対パスを書きます。台帳に同じパスを記録する場合は `storage.raw_data_location` にも記入します。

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

設計書では `models.nse.simulation.fluctuating_hydrodynamics: true` にします。生成後、ケース内の `config/fluctuating_hydrodynamics.yaml` に揺らぎの強さ `boltzmann_number` を設定します。[揺らぎの仕様](../../SolverLibrary/NSE/docs/physics/NSE_FLUCTUATING_HYDRODYNAMICS.md)を参照してください。

## NSEの計算種類と制約

この表の項目は `models.nse.simulation` に記入します。

| simulationの項目 | 選択肢・省略時の動作 |
|---|---|
| `scenario`（必須） | `taylor_green`, `hit`, `uniform_flow`, `imported_turbulence`, `shock_turbulence_interaction`, `shock_tube_turbulence_interaction` |
| `grid` | `uniform`（既定）, `sinh` |
| `viscosity` | `inviscid`, `constant`, `sutherland`（既定） |
| `convection` | `keep2`, `keep6`, `weno5z_roe`, `hybrid_keep6_weno5z`。省略時は衝撃波系でhybrid、それ以外でkeep6 |
| `forcing` | `none`（既定）, `petersen_livescu`, `watanabe2021` |
| `fluctuating_hydrodynamics` | `false`（既定）, `true` |

衝撃波系はWENOまたはhybridを選ぶ。sinh格子はTGV・一様流に限定する。
外力は一様・周期条件に限定する。Watanabe外力は本生成方式ではKEEP6系と粘性を
必要とし、揺らぎと併用できない。揺らぎは`sutherland`または`constant`を選び、TGV・HIT・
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
| `parallel` | MPI、OpenMP、CUDAの有効・無効 | CPUでMPIを使うなら `use_mpi: true` と `use_cuda: false` |
| `simulation.scenario` | どの計算をするか | `hit` は等方性乱流、`taylor_green` はTaylor–Green渦 |

### generated フォルダができたとき

`select.destination: local_generated` の初期値は、設計書があるフォルダからの相対パス `generated/gpe_case0001` です。
最上位の `destination.root` と `auto_case_number: true` を設定して、共有フォルダ直下で番号を付けます。
YAMLファイル名の `nse_case0047.yaml` は設計書の名前です。生成先の番号は、保存先にある実行環境やアーカイブを調べて最初の空き番号を選びます。
`--output` を付けた場合は指定パスが生成先になり、自動採番が無効になります。
生成前に `--dry-run` の `destination` と `case` を確認します。

## 同じ番号で再生成する

生成対象での計算・ファイル編集を終了してから、FrameWorkルートで実行します。Linuxの例では上で指定した `$designs/environment.yaml` を使います。ケース番号は実際の番号に変更してください。
自動採番の環境には対象の`--case-id`が必要。新しい番号は割り当てない。

### 設定を保持して環境だけ更新

```powershell
python ScriptLibrary/RunEnvironment/prepare_environment.py "$design" --update --case-id case0044 --dry-run
python ScriptLibrary/RunEnvironment/prepare_environment.py "$design" --update --case-id case0044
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
python ScriptLibrary/RunEnvironment/prepare_environment.py "$design" --replace --case-id case0044 --dry-run
python ScriptLibrary/RunEnvironment/prepare_environment.py "$design" --replace --case-id case0044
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
