# 共通台帳と条件比較

共通仕様は[ケース設定](CASE_CONFIGURATION.md)を参照。

## 概要台帳

新規の`case_index.csv`は次の12列を固定で持つ。拡張設定を追加しても列は増えない。

| 列 | 内容 |
|---|---|
| `case_key` | `model:case_id`形式の識別子 |
| `model`, `case_id`, `case_label` | モデル、番号、ラベル |
| `status`, `description` | ケースに記述された状態と説明（実行履歴ではない） |
| `profile`, `processes` | プロファイルとケースのMPIプロセス数 |
| `environment`, `case_path` | 実行環境名と設定の場所 |
| `registered_at_utc`, `updated_at_utc` | 初回登録・更新日時 |

設定の正本は`case.yaml`と明示参照した拡張YAML。台帳は設定編集に使わない。
通常の入力生成・実行に伴う同期では概要を更新する。

## 比較CSVを生成する

FrameWorkのルートで実行する例（PowerShell）。Linuxでは`python3`と`$HOME`を使う。
生成環境の`tools/global_case_index.py`からも同じオプションを使える。

```powershell
python ScriptLibrary/RunEnvironment/global_case_index.py --root "$HOME/ResearchRuns" --rebuild --index "$HOME/ResearchRuns/compare.csv" --case-key nse:case0001 --case-key nse:case0002 --columns grid.nx,time.dt,physics.nse.reynolds_number
```

Linux（bash）

```bash
python3 ScriptLibrary/RunEnvironment/global_case_index.py --root "$HOME/ResearchRuns" --rebuild --index "$HOME/ResearchRuns/compare.csv" --case-key nse:case0001 --case-key nse:case0002 --columns grid.nx,time.dt,physics.nse.reynolds_number
```

- `--case-key`を繰り返してケースを選ぶ。省略時は全ケース。
- `--columns`は合成後の設定の階層名をカンマ区切りで指定する。
- 概要12列に指定した条件列を追加する。あるケースにない条件は空欄になる。
- 全選択ケースに存在しない列名、存在しないケースキーはエラーにする。
- 配列はJSON形式で1セルに保存する。
- 最新の`case.yaml`と拡張YAMLを読み直す。過去の実行条件やソルバー内部の既定値は補完しない。
- 比較出力には`--index`で共通台帳とは別のファイルを指定する。

## 従来の全条件CSV

```powershell
python ScriptLibrary/RunEnvironment/global_case_index.py --root "$HOME/ResearchRuns" --rebuild --format full --index "$HOME/ResearchRuns/case_conditions_full.csv"
```

Linux（bash）

```bash
python3 ScriptLibrary/RunEnvironment/global_case_index.py --root "$HOME/ResearchRuns" --rebuild --format full --index "$HOME/ResearchRuns/case_conditions_full.csv"
```

階層名付きの全条件列を出力する。既存の分析処理が全条件CSVを必要とする場合に使う。

## 既存台帳の移行

概要列以外の列を持つ既存台帳は、通常の同期では従来どおり全条件を更新する。
概要形式への変更は次の明示的な再構築で行う。

```powershell
python ScriptLibrary/RunEnvironment/global_case_index.py --root "$HOME/ResearchRuns" --rebuild --format summary --dry-run
python ScriptLibrary/RunEnvironment/global_case_index.py --root "$HOME/ResearchRuns" --rebuild --format summary
```

Linux（bash）

```bash
python3 ScriptLibrary/RunEnvironment/global_case_index.py --root "$HOME/ResearchRuns" --rebuild --format summary --dry-run
python3 ScriptLibrary/RunEnvironment/global_case_index.py --root "$HOME/ResearchRuns" --rebuild --format summary
```

列が減る再構築では元ファイルを同じディレクトリの
`case_index.before-rebuild-<UTC日時>.csv`へ退避してから置換する。
再構築はroot直下の`environment.lock.json`を持つ実行環境を対象とするため、
移動済み・削除済みの環境は一覧から外れる。登録日時は同じcase_keyについて維持する。
`--dry-run`ではファイルを書き換えない。

既に生成済みの環境に入っている古いツールは、従来の全列形式で台帳を書き戻す。
概要形式へ移行する際は、同じ台帳を更新する環境のツールも新しい版へ揃えること。
