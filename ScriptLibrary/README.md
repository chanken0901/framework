# スクリプトライブラリ

通常の作業で主に使用するのは次の3コマンドです。最初のコマンドはFrameWork直下、
後の2つは生成した実行環境直下で実行します（Windowsは`python`、Linuxは`python3`）。

```text
python ScriptLibrary/RunEnvironment/prepare_environment.py "<環境設計書.yaml>" --framework-root "$PWD"
python tools/run_case.py --prepare
python tools/run_case.py --build
```

最初のコマンドでは`<環境設計書.yaml>`を使用する設計書のパスへ置き換えます。`--framework-root "$PWD"`で、現在のクローンをコピー元に指定します。

実行は`python tools/run_case.py --run`、後処理は生成環境の`tools/postprocess_case.py`を使います。
単成分NSEのFFTも`python tools/postprocess_case.py --task fft`から実行します。
`--task all`はParaView変換・乱流統計・FFTの3処理です。

| 場所 | 役割 |
| --- | --- |
| [RunEnvironment](RunEnvironment/README.md) | 主入口。環境生成、入力作成、実行、後処理 |
| [BuildSolver](BuildSolver/README.md) | 共通ビルド処理。通常はrun_caseから呼び出す |
| [SetupCase](SetupCase/) | ケースの採番とひな型の展開。RunEnvironmentから使用する |
| [WorkspaceLinks](WorkspaceLinks/README.md) | ワークスペースのリンク設定 |
| [Git](Git/README.md) | 現行Git手順とモノレポ移行記録 |
| [legacy](legacy/README.md) | 旧リポジトリ・旧研究プロジェクト生成ツールの保管場所 |

### 環境生成・ケース処理を変更するとき

| 変更するもの | 正本 |
|---|---|
| 環境生成時のモデル・初期条件の選択、ひな型の展開、同じケース番号での更新 | [RunEnvironment/generation](RunEnvironment/generation/) |
| ケースと拡張YAMLの合成、未記入欄の検査、実行プロファイルの選択 | [RunEnvironment/case_support](RunEnvironment/case_support/) |
| NSE・GPEのケースひな型 | [RunEnvironment/case_templates](RunEnvironment/case_templates/) |
| ケースからソルバー入力への変換 | [RunEnvironment/case_input.py](RunEnvironment/case_input.py) |
| 設計書・ケース・台帳の仕様 | [環境設計書](RunEnvironment/docs/ENVIRONMENT_V2.md)・[ケース設定](RunEnvironment/docs/CASE_CONFIGURATION.md)・[台帳](RunEnvironment/docs/CASE_INDEX.md) |
