# FrameWork Git運用マニュアル

- 更新日：2026年11月25日
- 対象：FrameWorkで計算を始める学生と、GitHubで共同開発する学生・教員
- 運用形態：ScriptLibrary・SolverLibrary統合モノレポ

> 本書は2026年8月19日のモノレポ移行後の運用を定義します。旧版に記載されていた`ScriptLibrary`と`SolverLibrary`の個別clone、個別sync、個別snapshotは現行運用では使用しません。

> コマンド表記: 共通コマンド欄（`console`）はWindowsのPowerShellとLinuxのbashでそのまま実行できます。ディレクトリ移動、Python、パス表記などOS固有の操作はWindows（PowerShell）とLinux（bash）を併記します。共通の対応表は[`docs/WINDOWS_LINUX_COMMANDS.md`](../WINDOWS_LINUX_COMMANDS.md)を参照してください。

## 1. はじめに

学生はまず、次のうち自分の目的に合う手順を選びます。端末や作業フォルダーの開き方は[操作の基本](README.md)を参照してください。

| 目的 | 最初にすること |
|---|---|
| 計算だけ行う | 教員が指定した配布タグまたはコミットを取得する。[計算利用者向けの取得手順](学生向け_FrameWork導入・Git開発手順書.md#5-計算利用者-安定版をクローンする) |
| 改修・文書修正を提案する | 自分のGitHubアカウントへforkし、PCにクローンする。[6章](#6-開発方式)から始める |
| 書き込み権限を持って共同開発する | 教員が案内した場合に公式リポジトリを直接クローンし、作業ブランチからPull Requestを出す。[6.2節](#62-公式リポジトリ直接方式)を参照する |

標準の流れは「公式の更新を取り込む → 作業ブランチを作る → 変更とテストを確認する → コミット・pushする → Pull Requestを出す」です。初回画面の詳しい操作は[学生向け導入・Git開発手順書](学生向け_FrameWork導入・Git開発手順書.md)、日々の操作は本書の[7章](#7-標準変更フロー)を参照してください。タグの発行、保護設定、リリース作業は管理者が扱います（11・12・18章）。

### 1.1 Gitを準備する

- **Windows**　[Git for Windowsの公式ページ](https://git-scm.com/install/windows)から端末の種類に合うインストーラー（通常はx64、ARM端末はARM64）を取得します。セットアップでは、PowerShellからGitを使える選択肢と、HTTPS認証に使うGit Credential Manager（GCM）を選びます。
- **更新**　Git for Windowsの標準インストーラーで導入済みなら、PowerShellで `git update-git-for-windows` を実行して案内に従えます。インストーラーから更新する場合は、同じ公式ページの最新安定版を使用します。[Git for Windowsの更新方法](https://gitforwindows.org/faq.html#how-do-i-update-git-for-windows-upon-new-releases)
- **Linux**　使っているディストリビューションのパッケージ管理ツールでGitを導入・更新します。大学の共用サーバーでは管理者の案内に従ってください。[LinuxのGit導入](https://git-scm.com/install/linux)

インストールや更新の後にPowerShellまたはbashを開き直し、`git --version` を実行します。Windowsで更新前のバージョンが表示される場合は `where.exe git`、Linuxでは `command -v git` で使用中の実行ファイルを確認します。Windows版は2026年11月25日の確認時点で2.56.1です。導入時は公式ページの最新安定版を確認してください。

GitとGitHubは別の役割を持ちます。GitはPCで変更履歴を管理し、GitHubは共有先とレビューの場になります。`commit` はPC内に履歴を残す操作、`push` はコミットを共有先へ送る操作です。Pull Request（PR）は変更の取り込みを依頼する際に作成します。

![fork方式でPCとGitHubの間を変更が移動する流れ](images/git-fork.png)

図の `origin` と `upstream` は接続先に付ける名前です。fork方式では `origin` が自分のfork、`upstream` が公式です。公式を直接クローンした場合は `origin` が公式を指します。送信前は `git remote -v` で接続先を確認します。

## 2. 現行の正本とリポジトリ境界

### 2.1 正式リポジトリ

```text
https://github.com/chanken0901/framework.git
```

既定ブランチは`main`です。正式なソース、設定、テスト、Markdown文書はこのリポジトリの`main`を正本とします。

### 2.2 モノレポ構成

```text
FrameWork/
├─ .git/
├─ .gitignore
├─ README.md
├─ ScriptLibrary/
├─ SolverLibrary/
├─ docs/
└─ 仕様書・手順書
```

`.git`はルートに1つだけあります。`ScriptLibrary`と`SolverLibrary`は独立リポジトリではなく、同一コミット、同一ブランチ、同一Pull Requestの対象です。

### 2.3 旧リポジトリ

旧`ScriptLibrary.git`と旧`SolverLibrary.git`は、移行前履歴の参照とロールバック確認のため当面保持します。

- 新規開発をpushしない
- 学生のclone先として案内しない
- モノレポ動作確認と配布版tag確認後にArchiveする
- 削除はせず、移行先URLをREADMEに明記する

### 2.4 移行用スクリプトと旧管理スクリプト

`ScriptLibrary/Git/migrate_to_monorepo.ps1`は移行記録用です。通常運用では再実行しません。

次のスクリプトは旧分離リポジトリ用で、現行モノレポの日常操作には使用しません。

```text
ScriptLibrary/legacy/Git/manage_scriptlibrary.py
ScriptLibrary/legacy/Git/manage_solverlibrary.py
ScriptLibrary/legacy/Git/manage_library_repositories.py
ScriptLibrary/legacy/Git/library_repositories.yaml
```

現行運用ではルートの`FrameWork`に対して標準Gitコマンドを使用します。

## 3. 文書の正本

Gitで差分レビューできるMarkdown版を文書内容の正本とします。Word版は配布・印刷用の同期成果物です。

| 文書 | 正本 | 配布版 |
|---|---|---|
| 学生向け導入・開発手順 | `学生向け_FrameWork導入・Git開発手順書.md` | 同名`.docx` |
| Git全体運用 | `GIT運用マニュアル.md` | 同名`.docx` |
| ビルド・実行 | `外部実行環境_生成・ビルド・実行手順書.md` | 同名`.docx` |

現状の`docs/office`は[資料一覧](../README.md)に記載した保管資料で、現行Markdownとの同期は保証されません。
現行手順はMarkdown版を参照します。Word版を新たに配布する場合は、Markdownから再生成し、内容・図・更新日を照合してから配布します。

## 4. 権限と役割

### 4.1 リポジトリ管理者

- GitHub設定、アクセス権、ブランチ保護を管理する
- `main`への取り込み方針とリリースtagを管理する
- 旧リポジトリのArchiveを管理する
- 秘密情報や大容量ファイル混入などの事故対応を行う

### 4.2 メンテナー・教員

- Pull Requestをレビューする
- 数値計算、テスト、文書の整合性を確認する
- 破壊的変更と互換性変更を承認する
- 学生の権限と担当範囲を調整する

### 4.3 学生開発者

- 原則としてforkと作業ブランチを使用する
- 1つのPull Requestを1つの目的に限定する
- 必要なテストを実行し、結果を記載する
- 指摘へ同じ作業ブランチで対応する

### 4.4 計算利用者

- 配布tagまたは管理者が指定したコミットを使用する
- ソースツリー内へ計算結果を保存しない
- 変更が必要になった場合は作業ブランチへ移行する

## 5. ブランチ運用

### 5.1 `main`

`main`は常に共有可能な基準状態とします。

- 直接pushしない
- Pull Requestを経由する
- force pushしない
- マージ前に対象範囲のテスト結果を確認する
- リリースtagは`main`上の確認済みコミットへ付ける

### 5.2 作業ブランチ

```text
feature/<github-id>-<topic>
fix/<github-id>-<topic>
docs/<github-id>-<topic>
test/<github-id>-<topic>
refactor/<github-id>-<topic>
hotfix/<topic>
```

例:

```text
feature/tanaka-add-gpe-observable
fix/sato-periodic-corner
docs/yamada-student-guide
```

ブランチ名は半角英数字、小文字、ハイフンを基本とし、空白、日本語、個人情報を避けます。

### 5.3 ブランチの寿命

作業ブランチは短期間で完了させます。長期ブランチを作る場合も、定期的に`main`との差分とテストを確認します。マージ後はローカル・リモートの作業ブランチを削除できます。

## 6. 開発方式

### 6.1 fork方式（学生の標準）

GitHubにログインし、公式リポジトリのページで **Fork** → **Create fork** を選びます。自分のアカウントに作成されたリポジトリを開いて **Code** → **HTTPS** のURLをコピーします。以下の `YOUR_GITHUB_ID` は自分のIDに置き換えます。例では計算用と区別するため、開発用フォルダーを `FrameWork-dev` としています。終わったコマンドの表示を確認し、次の行へ進みます。

```text
公式 upstream/main
        ↑ Pull Request
学生 origin/feature/...
        ↑ push
学生ローカル作業ブランチ
```

初回設定:

```powershell
git clone https://github.com/YOUR_GITHUB_ID/framework.git FrameWork-dev
Set-Location .\FrameWork-dev
git remote add upstream https://github.com/chanken0901/framework.git
git remote -v
```

Linux（bash）:

```bash
git clone https://github.com/YOUR_GITHUB_ID/framework.git FrameWork-dev
cd FrameWork-dev
git remote add upstream https://github.com/chanken0901/framework.git
git remote -v
```

`git remote -v` で `origin` に自分のfork、`upstream` に `chanken0901/framework` が表示されれば、接続設定は完了です。すでに `upstream` がある場合は、追加を繰り返す前に `git remote get-url upstream` で接続先を確認します。

### 6.2 公式リポジトリ直接方式

管理者が書き込み権限を付与した共同開発者だけが使用します。

```console
git clone https://github.com/chanken0901/framework.git FrameWork
```

この場合も作業ブランチとPull Requestを使います。クローン先を開き、`git remote -v` で `origin` が公式を指すことを確認します。

### 6.3 コミットの名前とHTTPS認証を準備する

初回はクローンしたFrameWorkのフォルダーで、コミットに記録する名前とメールアドレスを設定します。例の名前とアドレスは自分のものへ置き換えます。`--local` はこのクローンだけに適用されます。

```console
git config --local user.name "Your Name"
git config --local user.email "your-address@example.com"
git config --get user.name
git config --get user.email
```

アドレスを公開したくない場合は、GitHubの **Settings → Emails** に表示される自分の `noreply` アドレスを使えます。名前とアドレスはコミットに残る情報です。[コミット用メールの設定](https://docs.github.com/en/account-and-profile/how-tos/email-preferences/setting-your-commit-email-address)

初回pushなどで認証が必要になると、WindowsではGCMがブラウザーでのGitHubログインを案内します。forkを作ったアカウントでログインし、求められた場合は二要素認証を完了します。GitHubのアカウントパスワードはGitコマンドのHTTPS認証には使えません。トークン等をURL、コマンド履歴、相談メッセージに貼り付けないでください。[GitHubのHTTPS認証](https://docs.github.com/en/get-started/git-basics/caching-your-github-credentials-in-git)

## 7. 標準変更フロー

### 7.1 開始前確認

開発用にクローンしたフォルダーの直下をPowerShell、bash、またはVS Codeの統合ターミナルで開き、まず `git status` と `git remote -v` を実行します。変更が残っていれば[15.1節](#151-working-treeがcleanでない)を確認します。接続先が6章の想定と一致してから、該当する手順だけを1行ずつ実行します。途中でエラーが出たら後続のコマンドへ進まず、表示を確認します。

**fork方式**

```console
git fetch upstream --prune
git switch main
git merge --ff-only upstream/main
git log --oneline upstream/main..main
```

最後のコマンドに表示されるのは、公式の `main` にないローカル `main` のコミットです。空なら、次の節へ進みます。表示があれば、内容を残したまま[15.2節](#152-pullがfast-forwardできない)を確認します。fork側の `origin/main` が古いと、`git status` に `ahead` と出る場合があります。この手順では公式の `upstream/main` と比較する最後のコマンドを使います。

**公式リポジトリ直接方式**

```console
git fetch origin --prune
git switch main
git merge --ff-only origin/main
git log --oneline origin/main..main
```

最後のコマンドが空なら次の節へ進みます。`--ff-only` は、履歴が枝分かれしたときに自動でマージコミットを作らず停止する指定です。

### 7.2 ブランチ作成

```console
git switch -c docs/github-id-update-guide
git branch --show-current
```

`github-id` の部分を自分のGitHub IDに置き換えます。表示されたブランチ名を確認してからファイルを編集します。

### 7.3 編集と差分確認

```console
git status --short
git diff --stat
git diff
```

1つの変更がScriptLibraryとSolverLibraryの両方へ及ぶ場合は、同じブランチとPull Requestに含めます。これがモノレポ化の主要な利点です。

### 7.4 テスト

変更に最も近いテストから実行し、必要に応じて上位のスモークテスト、ビルド、計算比較へ広げます。

ScriptLibraryの代表的なPythonテスト:

```powershell
python -m unittest discover `
  -s .\ScriptLibrary\RunEnvironment\tests `
  -p "test_*.py"
```

Linux（bash）:

```bash
python3 -m unittest discover \
  -s ./ScriptLibrary/RunEnvironment/tests \
  -p "test_*.py"
```

NSE、GPE、CUDA、MPI、OpenMPの変更では、使用したプロファイル、コンパイラ、並列数、入力ファイル、結果をPull Requestへ記録します。

### 7.5 ステージ

`git status --short` で変更ファイル名を確認し、`path/to/source` と `path/to/test` は今回の実際のファイルパスに置き換えます。どちらか1ファイルだけの変更なら、その1ファイルだけ指定します。

```console
git add -- path/to/source path/to/test
git diff --cached --stat
git diff --cached
```

混在した作業ツリーで`git add -A`や`git add .`を使用しません。ステージ後に生成物、個人設定、不要な文書一時ファイルが入っていないことを確認します。

### 7.6 コミット

```console
git commit -m "KEEP6の周期境界精度テストを追加"
```

コミットメッセージは動詞を含む具体的な説明にします。

- `NSEハイブリッド流束の切替判定を修正`
- `GPE虚時間発展の計測ログを追加`
- `学生向けclone手順をモノレポ構成へ更新`

### 7.7 pushとPull Request

次の2行で、現在のブランチが自分の作業ブランチであり、`origin` が自分のfork（直接方式の場合は書き込みを許可された公式リポジトリ）であることを確認します。

```console
git branch --show-current
git remote -v
```

ブランチ名が `main` でも空欄でもないことを確認したら、次を実行します。`HEAD` は現在のコミットを指し、この指定では現在のブランチを同じ名前で `origin` へ送ります。`-u` を付けると、同じ作業ブランチでの次回以降は `git push` で更新できます。

```console
git push -u origin HEAD
```

GitHubで **Compare & pull request** を開きます。バナーが出ていなければ公式リポジトリの **Pull requests → New pull request** を開き、fork方式では **compare across forks** を選びます。次の接続先とブランチを確認してから、差分と説明を確認し、**Create pull request** を押します。

| 項目 | fork方式 | 公式リポジトリ直接方式 |
|---|---|---|
| base repository / base | `chanken0901/framework` の `main` | `chanken0901/framework` の `main` |
| head repository / compare | 自分のforkの作業ブランチ | 公式リポジトリの作業ブランチ |

Pull Requestの本文には、変更の目的、主な変更ファイル、利用者・数値結果・互換性への影響、実行したテストと結果、未確認事項を書きます。開発途中で共有する場合はDraftを選び、レビューを依頼できる状態になったら **Ready for review** にします。指摘に対応するときは同じ作業ブランチで修正・コミット・pushすると、同じPRが更新されます。

公式資料　[フォークからPRを作る](https://docs.github.com/en/pull-requests/how-tos/create-pull-requests/creating-a-pull-request-from-a-fork) ／ [PRを作る](https://docs.github.com/en/pull-requests/how-tos/create-pull-requests/creating-a-pull-request)

## 8. Pull Requestの範囲

### 8.1 1 PR 1目的

機能追加、無関係な整形、文書整理を同じPull Requestへ混在させません。レビュー不能な大規模変更は、機能を壊さない単位へ分割します。

### 8.2 ソースとテスト

挙動変更には原則としてテストを含めます。テスト追加が困難な場合は、理由と手動確認方法をPull Requestへ記載します。

### 8.3 文書同期

入力形式、設定値、ビルド方法、出力仕様を変更した場合、対応するREADME、設計書、手順書を同じPull Requestで更新します。

### 8.4 数値計算変更

離散化、境界条件、時間積分、並列化、GPU処理を変更した場合は、最低限次を記録します。

- 使用した入力条件
- 格子点数、時間刻み、ステップ数
- 並列構成
- 基準結果との比較
- 保存量、誤差、安定性、性能への影響
- CPU/GPUまたは並列数を比較した場合の測定条件

## 9. レビュー基準

レビュアーは次を確認します。

- 変更目的と実装が一致している
- 意図しないファイルが含まれていない
- 生成物、計算結果、秘密情報がない
- 境界条件、添字範囲、並列領域、入出力が破綻していない
- テストが変更内容を検証している
- 文書が実装と一致している
- 後方互換性または移行方法が説明されている
- `main`へ取り込める単位になっている

重大な数値変更は、作成者以外の計算確認を推奨します。

## 10. マージ方式

| 変更 | 推奨方式 | 理由 |
|---|---|---|
| 通常の小規模PR | Squash and merge | 1 PRを1つの論理コミットとして残す |
| 複数の意味あるコミットを保持するPR | Create a merge commit | コミット単位の履歴を保持する |
| 外部履歴や別リポジトリを統合する移行 | Create a merge commit必須 | 親履歴を到達可能な状態で保持する |
| Rebase and merge | 原則使用しない | コミットIDが変わり、履歴追跡が難しくなる |

2026年8月19日のモノレポ移行PRは、ScriptLibraryとSolverLibraryの履歴保持のためCreate a merge commitで統合されています。

## 11. リリースとtag

### 11.1 tagの目的

tagは論文、発表、学生配布、再現計算で使用したソース版を固定します。通常開発は`main`、再現計算は指定tagを使用します。

学生配布タグ名の例を示します。実際に使用するタグは教員に確認し、公式リポジトリのTags画面で存在を確認します。

```text
v1.0.0-student
```

### 11.2 命名

原則としてSemantic Versioning形式を使用します。

```text
vMAJOR.MINOR.PATCH
```

- MAJOR: 入力・API・結果に大きな非互換変更
- MINOR: 後方互換な機能追加
- PATCH: バグ修正、文書修正、小変更

用途を明示する必要がある場合は`-student`、`-benchmark`などを付けます。

### 11.3 tag作成

tag作成は管理者がcleanな新規cloneまたは確認済み`main`で行います。

```console
git switch main
git pull --ff-only origin main
git status
git tag -a v1.0.1-student -m "Student release v1.0.1"
git push origin v1.0.1-student
```

既存tagを移動・上書きしません。誤りがある場合は新しいPATCH版を作成します。

## 12. GitHub設定の推奨

`main`へbranch protection ruleまたはrulesetを設定します。

- Pull Requestを必須にする
- force pushを禁止する
- branch deletionを禁止する
- 会話の解決を必須にする
- 少なくとも1名の承認を必須にする
- 将来CIを導入したら必要チェックを必須にする
- 管理者にも原則として同じ規則を適用する

現在CIが未設定の場合、存在しないチェックを必須にしません。先にCIを追加して安定稼働を確認してからrulesetへ組み込みます。

## 13. `.gitignore`とファイル配置

### 13.1 Git管理するもの

- ソースコード
- CMake、YAML、JSON、スキーマ
- 小規模な検証データ
- テスト
- Markdown、Word、Excelの正式文書

### 13.2 Git管理しないもの

- `build/`、`cmake-build-*`
- `CMakeFiles/`、`CMakeCache.txt`
- `*.o`、`*.obj`、`*.mod`、`*.smod`
- `*.exe`、`*.dll`、`*.so`、`*.a`、`*.lib`
- `__pycache__/`、`*.pyc`、`.pytest_cache/`
- `output/`、SLF、VTI、PVD、checkpoint
- `fort.*`、大容量ログ、一時ファイル
- Officeの`~$`一時ファイル
- 個人用ショートカット、秘密情報、ローカル専用設定

新しい生成物を発見した場合、個人のグローバルignoreだけで隠さず、チーム全体に不要ならルート`.gitignore`更新をPull Requestで提案します。

### 13.3 大容量データ

計算結果はNAS、研究データストレージ、オブジェクトストレージなどへ保存します。ソースリポジトリへ直接追加しません。Git LFSを導入する場合は、対象形式、容量、保存料金、取得方法を管理者が決定します。

## 14. NAS・共有フォルダ・複数端末

Git操作は各端末のローカルSSD上のcloneで行います。NASは計算データまたは配布ミラーとして使用し、Git作業コピーの正本にしません。

標準同期:

```text
PC Aのclone → commit/push → GitHub → fetch/pull → PC Bのclone
```

フォルダ同期ソフトで`.git`を双方向同期しません。複数端末で同じブランチを使う場合、端末を移る前にcommitとpushを完了します。

## 15. 例外・障害対応

### 15.1 working treeがcleanでない

```console
git status --short
git diff
git diff --cached
```

正式変更、作業途中、生成物に分類します。判断できない状態で一括削除や一括復元を行いません。

### 15.2 pullがfast-forwardできない

```console
git status
git log --oneline --graph --decorate --all -30
git remote -v
```

自動merge、自動rebase、force pushを行わず、どの変更を残すかレビュー担当者と決めます。

### 15.3 一時退避

最初に`git branch --show-current`で作業ブランチ名を控えます。
stashは編集途中の変更をPC内に一時保存する仕組みで、GitHubへのバックアップにはなりません。

```console
git stash push -u -m "同期前の一時退避"
git stash list
```

同期後、控えた元の作業ブランチへ`git switch`で戻ってから次を実行します。共有`main`へ変更を戻しません。

```console
git stash pop
git status
```

競合した場合は操作を止め、担当者と差分を確認します。stashを消す前にすべての変更が戻ったことを確認します。

### 15.4 誤コミット

push前でも、共有予定の履歴を書き換える前に担当者へ確認します。push済みコミットは原則としてrevertで打ち消します。

```console
git revert COMMIT_SHA
git push
```

`git reset --hard`とforce pushで共有履歴を作り直しません。

### 15.5 秘密情報をコミットした

直ちに管理者へ連絡し、該当資格情報を失効・再発行します。ファイルを次のコミットで削除するだけでは、過去履歴から秘密情報は消えません。履歴除去が必要な場合は管理者が影響範囲と手順を決定します。

### 15.6 大容量ファイルをpushした

新たなpushを止め、管理者へ連絡します。共有履歴の削除はforce pushを伴う可能性があるため、個人判断で実行しません。

### 15.7 認証エラーや書き込み拒否

- `403`、`Permission denied`、`Repository not found` が出たら、`git remote -v` とブラウザーで開いているGitHubアカウントを確認します。fork方式のpush先は自分のforkです。非公開リポジトリの場合は、そのアカウントに閲覧権限があるか教員へ確認します。
- `non-fast-forward` でpushできない場合は、別端末などから同じブランチに変更が送られていないか確認します。`git fetch origin` の後に `git status -sb` と `git branch -vv` を実行すると、追跡先が設定済みなら差が表示されます。共有履歴を書き換える前に、担当者と残す変更を確認します。
- `not a git repository` が出るときは、開いているフォルダーを確認します。クローンしたFrameWork直下を開き直し、`git rev-parse --show-toplevel` でリポジトリルートが表示されることを確認します。

## 16. `detected dubious ownership`

最初に、エラーに表示されたフォルダが自分のローカルクローンか、NASや別ユーザー所有のコピーかを確認します。

教材の配布用コピーや所有者を確認できない共有フォルダーでは、まず自分のローカル作業フォルダーへクローンし直してください。アクセス元と所有者が確認済みで、自分が管理する作業コピーである場合に限り、対象フォルダーの正確なパスを登録します。

```powershell
$frameworkRoot = Read-Host 'エラーに表示されたFrameWorkの絶対パス'
git config --global --add safe.directory ($frameworkRoot.Replace('\', '/'))
```

Linux（bash）:

```bash
read -r -p 'エラーに表示されたFrameWorkの絶対パス: ' framework_root
git config --global --add safe.directory "$framework_root"
```

`safe.directory "*"`は使用しません。

## 17. 開発終了時チェックリスト

- [ ] `git status --short`を確認した
- [ ] 意図したファイルだけをステージした
- [ ] `git diff --cached`を確認した
- [ ] 対象範囲のテストが成功した
- [ ] コミットメッセージが具体的である
- [ ] 作業ブランチをpushした
- [ ] Pull Requestのbaseが公式`main`である
- [ ] 数値変更の条件と結果を記録した
- [ ] 関連文書を更新した
- [ ] 秘密情報と大容量生成物が含まれていない

## 18. 管理者のリリースチェックリスト

- [ ] Pull Requestが承認・マージ済みである
- [ ] `main`を新規cloneして確認した
- [ ] ScriptLibraryとSolverLibraryの必須テストが成功した
- [ ] 対象ソルバーを少なくとも1プロファイルでビルドした
- [ ] サンプル計算と出力確認が成功した
- [ ] 手順書と実装が一致している
- [ ] 作業ツリーがcleanである
- [ ] tag名とリリース説明を確認した
- [ ] tagをGitHubへpushした
- [ ] 学生へclone URL、tag、既知の制約を案内した

## 19. 禁止事項

- `main`への直接push
- `git push --force`または`git push -f`
- 通常作業での`git reset --hard`
- 通常作業での`git clean -fd`
- 旧ScriptLibrary・SolverLibraryへの新規開発push
- モノレポ移行スクリプトの再実行
- 理由を確認しない履歴書き換え
- NAS上の共有コピーでの直接開発
- 秘密情報、計算結果、ビルド生成物のコミット
- 既存tagの付け替え

## 20. 作業前とマージ後に確認すること

| タイミング | fork方式 | 公式リポジトリ直接方式 |
|---|---|---|
| 作業を始める | 公式 `upstream/main` を取り込み、作業ブランチを作る | 公式 `origin/main` を取り込み、作業ブランチを作る |
| PRを出す | 確認した作業ブランチを自分のforkへpushし、公式 `main` 宛てにPRを作る | 確認した作業ブランチを公式にpushし、公式 `main` 宛てにPRを作る |
| PRがマージされた | 7.1節のfork方式を実行し、公式 `upstream/main` からローカル `main` を更新する | 7.1節の直接方式を実行し、公式 `origin/main` からローカル `main` を更新する |

作業ブランチの削除は任意です。GitHub上でPRが**マージ済み**であることと、作業ブランチに未送信のコミットや保存していない作業がないことを確認します。通常の削除で、Squash and mergeによるコミットIDの違いなどから `git branch -d` が拒否されることがあります。その場合はブランチを残し、必要に応じて担当者に確認します。

## 21. 相談時に必要な情報

```console
git status
git branch -vv
git remote -v
git log --oneline --graph --decorate --all -30
git --version
```

秘密情報を除いた上で、実行コマンド、エラー全文、期待結果、実際の結果、OS、ブランチ、対象コミットを添えて管理者へ連絡します。

## 22. 公式参考資料

- [Git for Windowsの入手先](https://git-scm.com/install/windows)
- [GitHubリポジトリをクローンする](https://docs.github.com/en/repositories/creating-and-managing-repositories/cloning-a-repository)
- [GitHubリポジトリをフォークする](https://docs.github.com/en/pull-requests/how-tos/work-with-forks/fork-a-repo)
- [GitHubの認証にGCMを使う](https://docs.github.com/en/get-started/git-basics/caching-your-github-credentials-in-git)
- [Gitのpushコマンド](https://git-scm.com/docs/git-push)
- [GitHubのルールセット](https://docs.github.com/en/repositories/configuring-branches-and-merges-in-your-repository/managing-rulesets/about-rulesets)
