# 資料一覧

研究を始める学生は、[学生向け 研究開始の全体手順書](guides/学生向け_研究開始の全体手順書.md)から始めてください。研究の準備、最初の計算、結果の報告までを案内しています。
端末・フォルダ・ファイルの基本操作は[はじめてのFrameWork：読む順番とパソコン操作](guides/README.md)を参照してください。

ライブラリ構成と入口は[ソルバー一覧](../SolverLibrary/README.md)を参照してください。
NSE／ReactingFlowの仕様本文は、各ライブラリ内で内容別フォルダに整理している。
この一覧は共通運用資料とソルバー別索引をつなぐ入口であり、仕様本文を重複して置かない。

## 普段参照する手順書

Git や GitHub が初めての場合は、[学生向け Git と GitHub の導入手順書](guides/学生向け_Git_GitHub導入手順書.md)から始めてください。

- [学生向け Gemini と Google ドライブの導入手順書](guides/学生向け_Gemini_Googleドライブ導入手順書.md)

### FrameWork の手順書

初めて FrameWork を自分の GitHub で管理する場合は、[学生向け FrameWork の取得と個人 Git 管理手順書](guides/学生向け_FrameWorkの取得と個人Git管理手順書.md)から進めてください。

- [PC別 開発環境の構築・ソフトウェア導入](guides/開発環境_構築・ソフトウェア導入手順書.md)
- [コードを自分で拡張する開発手順書](guides/コード拡張_開発手順書.md)
- [ライブラリ構成・保存場所の整理方針](development/REPOSITORY_LAYOUT.md)
- [NSE用途別資料一覧](../SolverLibrary/NSE/docs/README.md)
- [ReactingFlow用途別資料一覧](../SolverLibrary/ReactingFlow/docs/README.md)
- [FrameWork の計算利用と共同開発の詳細](guides/学生向け_FrameWork導入・Git開発手順書.md)
- [FrameWork の Git 運用](guides/GIT運用マニュアル.md)
- [共通設計書でGPE・NSEを選ぶ](../ScriptLibrary/RunEnvironment/docs/ENVIRONMENT_V2.md#新規作成とケース編集)
- [実行環境の生成・ビルド・実行](guides/外部実行環境_生成・ビルド・実行手順書.md)
- [ParaView後処理](guides/後処理_ParaView可視化手順書.md)
- [Windows／Linuxコマンド対応](WINDOWS_LINUX_COMMANDS.md)
- [NSE仕様書](../SolverLibrary/NSE/docs/overview/NSE_SOLVER_SPECIFICATION.md)
- [GPE仕様書](guides/GPE_GP3Dコード全体仕様書.md)
- [コピー元・生成先・計算機のプリセットと登録方法](../ScriptLibrary/RunEnvironment/docs/ENVIRONMENT_OPTIONS.md)

## 保管資料

- `office/`：Word版の詳細資料を保管しています。共通設計書から始める手順は[最新のMarkdown手順](../ScriptLibrary/RunEnvironment/docs/ENVIRONMENT_V2.md#新規作成とケース編集)を参照してください。Word版の詳しいコマンド例には、作成時点の設計書の形式も掲載しています。
- `tables/`：ストレージ試算と実行環境選択肢台帳。内容は変更していない。
- `development/`：モノレポ移行記録。
- ソルバー固有の詳細仕様・検証手順は各ソルバーの`docs/`に保持する。

## 2026-09-11 配置整理

以下は以前の整理記録。2026-10-14には追加でNSE／ReactingFlowの57文書を
内容別サブフォルダへ移動し、リンク・manifest・生成時の案内を更新した。
ファイル名と本文の仕様は維持し、移動前の場所に重複コピーは残していない。

ファイル削除・機能削除は行っていない。ルートのMarkdown手順書は`guides/`、
Word版は`office/`、Excel資料は`tables/`へ移動した。Markdownの関連リンクを更新した。
Word・Excelの内容や埋め込みリンクは変更していない。古い本文中のルート配置は本一覧に読み替える。

旧運用ツールは`ScriptLibrary/legacy/`に保管し、現行の生成・ビルド・実行経路は保持した。
過去の`build-stage*-validation`6フォルダは`build/archived-validation/`へ移動した。
その中のCMakeキャッシュは移動前の絶対パスを含むため**検証記録として保管し、直接再ビルドしない**。
再利用が必要なら元のルート配置へ戻すか、新しいビルドフォルダでCMakeを構成し直す。
現在使用中の`build/nse-*`、`build/gpe-*`と`.codex-build/`は移動していない。

ソース、未コミットの開発成果、既存計算結果、参考文献、ショートカットは維持した。
配置のみの整理なのでディスク使用量は減らない。
