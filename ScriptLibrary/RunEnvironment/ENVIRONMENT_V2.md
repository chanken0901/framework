# 計算種類から環境を作る（設計書バージョン2）

更新日: 2026-11-19

環境設計書では「どういう計算をするか」を選ぶ。
格子数、領域、初期状態、時間、入力ファイルなどは生成後の`case.yaml`で設定する。
入口は[environment.nse.v2.yaml](environment.nse.v2.yaml)。現時点のシナリオ生成は
単成分NSEに対応する。GPE・多成分NSEは既存のバージョン1を使用できる。
同じ番号での更新・作り直しは両バージョンに対応する。

## 環境設計書

```yaml
schema_version: 2
environment_id: shock_tube_run
select:
  source: local_framework
  destination: windows_research_runs
  model: nse
  target: windows_gnu_msmpi
  execution: release
  scheduler: disabled
  archive: none
parallel:
  use_cuda: true
  use_mpi: false
  use_openmp: false
simulation:
  scenario: shock_tube_turbulence_interaction
  grid: uniform
  viscosity: sutherland
  convection: hybrid_keep6_weno5z
  forcing: none
  fluctuating_hydrodynamics: false
case:
  label: shock_tube_turbulence
  project_name: NSEResearch
```

`select.case`は使わない。`case`はID・ラベル・説明・プロジェクト名・data_rootの
メタデータだけを受け付ける。`case.settings`や`case.template`は指定しない。
数値条件用の`flow`・`grid`・`time`等を環境設計書の最上位へ書くことも拒否する。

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
必要とし、揺らぎと併用できない。揺らぎにはconstant粘性が必要で、TGV・HIT・
一様流に対応する。粘性離散化はKEEP6系でCENTRAL6、それ以外はFV2を初期値とする。
揺らぎでは対応するCENTRAL6指定を使用する。詳細な実行条件は入力生成時にも検証する。

保存乱流を取り込む計算では、既存仕様どおり物性・Re・Mach等を元データから継承する。
元データの粘性モデル・物性も目的に合うことを確認する。

## 新規作成とケース編集

FrameWorkルートから実行する（Linuxは`python3`）。

```powershell
python ScriptLibrary/RunEnvironment/prepare_environment.py ScriptLibrary/RunEnvironment/environment.nse.v2.yaml --dry-run
python ScriptLibrary/RunEnvironment/prepare_environment.py ScriptLibrary/RunEnvironment/environment.nse.v2.yaml
```

通常の生成では空き番号を採番する。生成先はログで確認する。
選んだシナリオに必要な`flow`、`boundary`、`numerics`と必要な拡張YAMLが揃う。
数値条件は`case.yaml`、揺らぎの強度は`config/fluctuating_hydrodynamics.yaml`で編集する。

```yaml
grid:
  nx: "__REQUIRED__"
  ny: "__REQUIRED__"
  nz: "__REQUIRED__"
```

`__REQUIRED__`は未設定の印で、数値やパスへ置き換える。数値は文字列にせず記述する。
既定値として入っている他の条件も確認する。`time.t_max`と`time.nsteps`は両方設定する。
未設定項目がある間は`input.dat`を生成しない。`--prepare`も未設定項目の一覧を
示して停止する。必須欄を削除して省略値に任せず、値を埋めてから進む。

生成先の`cases/<case_id>/docs/README.md`が編集ガイドの入口。
編集後は実行環境ルートで次を実行する。

```powershell
python tools/run_case.py --prepare
python tools/run_case.py --validate-only
```

環境設計書は作成時の指定、生成後の`case.yaml`・`config/`は実行条件の正本。
環境設計書を編集してもケースの条件は自動変更されない。

## 同じ番号で再生成する

生成対象での計算・ファイル編集を終了してから実施する。
自動採番の環境には対象の`--case-id`が必要。新しい番号は割り当てない。

### 設定を保持して環境だけ更新

```powershell
python ScriptLibrary/RunEnvironment/prepare_environment.py ScriptLibrary/RunEnvironment/environment.nse.v2.yaml --update --case-id case0044 --dry-run
python ScriptLibrary/RunEnvironment/prepare_environment.py ScriptLibrary/RunEnvironment/environment.nse.v2.yaml --update --case-id case0044
```

- `cases/`内の設定、拡張、入力データ、結果、notesを保持する。
- 環境直下の独自データ・結果フォルダ、独自configも保持する。
- ソルバー、ツール、templates、machine設定、実行環境の管理ファイルは再生成する。
  `SolverLibrary/`・`ScriptLibrary/`・`tools/`内の独自変更や`build/`は新環境へ移さず、退避側に残る。
- 旧inputとresolved_caseは再利用しない。設定が完成していれば入力を再生成・検証し、
  `__REQUIRED__`を含むケースは編集途中として更新できる。
- 更新するケースの`docs/`を再作成し、旧docsは`docs.previous-<識別子>/`にも保持する。
- `simulation`の選択は既存caseへ上書きしない。実際のケースに対応するprofileを検証する。
  モデルを変更する場合は更新モードを使えない。

外部データへの絶対パスはそのまま保持する。大きな結果も一時環境へコピーするため、
更新時には旧環境と新環境の両方を置ける空き容量が必要になる。

### ケースも選び直して作り直す

```powershell
python ScriptLibrary/RunEnvironment/prepare_environment.py ScriptLibrary/RunEnvironment/environment.nse.v2.yaml --replace --case-id case0044 --dry-run
python ScriptLibrary/RunEnvironment/prepare_environment.py ScriptLibrary/RunEnvironment/environment.nse.v2.yaml --replace --case-id case0044
```

新しいsimulationに対応した未設定のcase.yamlを作る。旧設定・データ・結果は新環境へ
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
