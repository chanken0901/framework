# 学生向け FrameWork導入・Git開発手順書

更新日: 2026年11月25日
対象リポジトリ: `https://github.com/chanken0901/framework.git`  
対象: FrameWorkを用いて計算する学生、およびソースコード・設定・文書の開発に参加する学生

> 重要: 現在のFrameWorkはモノレポです。`ScriptLibrary`と`SolverLibrary`は、同じ`framework`リポジトリの中にあります。旧`ScriptLibrary.git`と旧`SolverLibrary.git`はクローンしません。

> コマンド表記: OS固有の操作はWindows（PowerShell）とLinux（bash）を併記します。共通コマンド欄（`console`）は両方の端末でそのまま実行できます。パスやシェル操作の読み替えは[`docs/WINDOWS_LINUX_COMMANDS.md`](../WINDOWS_LINUX_COMMANDS.md)も参照してください。

## はじめて読む方へ

パソコン操作に不慣れな方は、先に[操作の基本](README.md)を確認してください。
本書の第5・6・7章は**別々の取得方法**です。目的に合う一つだけを実施します。
取得できたら計算利用者は実行手順書へ、開発参加者は第8章へ進みます。
コマンドは1行ずつ実行し、エラーが出たら次の行へ進まず、表示を確認してください。

![編集・保存・コミットから公式版への取り込みまで](images/git-changes.png)

保存、コミット、pushは別の操作です。`Ctrl+S`だけではGitの履歴やGitHubへ反映されません。
`git add`は記録対象の選択であり、ファイルを別フォルダへ移動する操作ではありません。
Pull Requestは確認依頼なので、作成しただけでは公式版は変更されません。

## 1. この手順書でできること

本書で自分の目的に合う章を選ぶと、次の作業ができるようになります。

- 安定版を取得して計算に使用する
- 開発用のリポジトリを自分のPCへクローンする
- 自分専用の作業ブランチを作る
- 変更をコミットしてGitHubへ送る
- Pull Requestを作ってレビューを依頼する
- 教員や他の学生が更新した最新版を安全に取り込む
- よくあるGitエラーから復旧する

計算だけを行う人は第5章、開発にも参加する人は第6章以降を使用してください。

## 2. 現在のリポジトリ構成

クローン後の基本構成は次のとおりです。

```text
FrameWork/
├─ .git/                  Git管理情報。編集・削除しない
├─ .gitignore             生成物や計算結果をGitから除外する規則
├─ README.md              最初に読む案内
├─ ScriptLibrary/         ケース生成、ビルド、実行環境、Git補助資料
├─ SolverLibrary/         NSE・GPEソルバー本体、設定、テスト
└─ docs/                  README.mdが資料一覧
   ├─ guides/             学生向け導入、Git運用、実行・後処理手順書
   ├─ office/             既存Word版
   └─ tables/             台帳・試算表
```

Gitリポジトリは最上位の`FrameWork/.git`だけです。`ScriptLibrary`と`SolverLibrary`を別々にクローン、pull、commit、pushしてはいけません。

## 3. 用語を最初に理解する

| 用語 | 意味 |
|---|---|
| リポジトリ | Gitで履歴管理されるプロジェクト一式 |
| クローン | GitHubのリポジトリをPCへ複製する操作 |
| `main` | 全員で共有する基準ブランチ。直接編集・直接pushしない |
| ブランチ | 個人の変更を安全に分離する作業線 |
| コミット | 変更内容と説明を履歴として記録する操作 |
| push | ローカルのコミットをGitHubへ送る操作 |
| pull | GitHubの更新をローカルへ取り込む操作 |
| Pull Request | 作業ブランチを`main`へ取り込むためのレビュー依頼 |
| fork | 公式リポジトリを自分のGitHubアカウントへ複製する操作 |
| `origin` | 通常、自分がクローンしたGitHubリポジトリの名前 |
| `upstream` | fork運用で使う公式`chanken0901/framework`の名前 |
| tag | 再現可能な配布版を示す固定ラベル |

## 4. 作業方法を選ぶ

### 4.1 計算だけを行う

担当者が指定した配布タグを使用します。本書の`v1.0.0-student`は配布タグ名の例であり、取得先に存在することを第5章で確認します。ソースを変更せず、入力ファイルや計算結果はリポジトリ外の実行環境へ置きます。第5章へ進んでください。

### 4.2 開発にも参加する（推奨）

自分のGitHubアカウントへforkし、作業ブランチから公式リポジトリへPull Requestを送ります。学生が多い場合に最も安全な方法です。第6章へ進んでください。

### 4.3 公式リポジトリへの書き込み権限を持つ

公式リポジトリを直接クローンできますが、`main`へ直接pushせず、必ず作業ブランチとPull Requestを使用します。第7章へ進んでください。

## 5. 計算利用者: 安定版をクローンする

### 5.1 必要なもの

ソフトが未導入のPCでは、[PC別の環境構築手順書](開発環境_構築・ソフトウェア導入手順書.md)から準備します。
Git・Python・コンパイラ・MPI等の役割と、OS別のインストール方法を確認できます。

WindowsではGit for WindowsとPowerShellを用意します。LinuxではGitと端末を用意します。ソルバーのコンパイラ、MPI、CUDA、FFTWなどは、使用する計算方式に応じて別途必要です。

Windowsでの導入手順です。

1. PowerShellで `git --version` を実行します。Gitが入っていない場合や、古い版を更新する場合は次へ進みます。
2. [Git for Windowsの公式ダウンロードページ](https://git-scm.com/install/windows)を開き、Windowsの「設定」→「システム」→「バージョン情報」のシステムの種類に合う `x64 Setup` または `ARM64 Setup` を選びます。
3. ダウンロードしたインストーラーを実行します。PATHの選択では `Git from the command line and also from 3rd-party software` を選びます。資格情報ヘルパーの選択では `Git Credential Manager` を選び、インストールを完了します。
4. PowerShellとVS Codeを閉じて開き直します。新しいPowerShellで次を実行します。

```powershell
git --version
where.exe git
git credential-manager --version
```

1行目でGitのバージョン、2行目で実行ファイルの場所、3行目でGit Credential Managerのバージョンを確認します。Gitが見つからない場合は、端末を開き直したか、手順3でPATHに追加する選択肢を選んだかを確認します。共有PCで導入権限がない場合は、計算機管理者に依頼してください。

Linuxでは、ディストリビューションのパッケージ管理で[Gitを導入](https://git-scm.com/install/linux)し、`git --version` で確認します。

### 5.2 Windowsで安定版を取得する

ローカルSSD上の短いパスを使用します。OneDrive、ネットワークドライブ、NASへ直接クローンしないでください。
以下ではホームフォルダ内の `Research` を保存先にします。別の場所なら、クローン前に `$cloneParent` にそのフォルダを指定します。`git clone` が成功したことを確認してから `Set-Location` で移動します。すでに `FrameWork` フォルダがある場合は第13.1節を参照してください。

```powershell
$cloneParent = Join-Path $env:USERPROFILE 'Research'
New-Item -ItemType Directory -Path $cloneParent -Force
Set-Location -LiteralPath $cloneParent
git clone https://github.com/chanken0901/framework.git FrameWork
Set-Location -LiteralPath .\FrameWork
git tag --list
```

### 5.3 Linuxで安定版を取得する

`git clone` が成功したことを確認してから `cd FrameWork` で移動します。

```bash
mkdir -p "$HOME/Research"
cd "$HOME/Research"
git clone https://github.com/chanken0901/framework.git FrameWork
cd FrameWork
git tag --list
```

一覧に担当者から指定されたタグがあることを確認してから、次を実行します。
以下は指定タグが`v1.0.0-student`の場合の例です。別の名前なら置き換えます。

```console
git switch --detach refs/tags/v1.0.0-student
```

タグが見つからない場合はそこで止め、取得先と指定版を担当者に確認します。
タグを自分で作ったり、代わりに`main`で計算を始めたりしません。
上記はWindows・Linuxのどちらで取得した場合も必要です。

### 5.4 取得結果を確認する

次のコマンドはWindows／Linux共通です。

```console
git status
git tag --points-at HEAD
git remote -v
```

期待する状態は次のとおりです。

- `git tag --points-at HEAD` の一覧に指定したタグ名が含まれる
- `ScriptLibrary`と`SolverLibrary`の両方が存在する
- `git status`に意図しない変更が表示されない

> 安定版タグでは`detached HEAD`と表示されます。計算利用だけなら正常です。この状態でソースを編集・コミットしないでください。開発する場合は第6章または第7章の方法で`main`から作業ブランチを作ります。

### 5.5 計算を始める前の確認

```powershell
Test-Path .\ScriptLibrary\BuildSolver\build_model.py
Test-Path .\SolverLibrary\NSE\CMakeLists.txt
Test-Path .\SolverLibrary\GPE\gp3d\CMakeLists.txt
```

Linux（bash）:

```bash
test -f ./ScriptLibrary/BuildSolver/build_model.py && echo "BuildSolver: OK"
test -f ./SolverLibrary/NSE/CMakeLists.txt && echo "NSE: OK"
test -f ./SolverLibrary/GPE/gp3d/CMakeLists.txt && echo "GPE: OK"
```

Windowsでは3行とも`True`、Linuxでは`BuildSolver: OK`、`NSE: OK`、`GPE: OK`が表示されれば基本ファイルは取得できています。具体的なビルド・実行方法は[実行手順書](外部実行環境_生成・ビルド・実行手順書.md)を参照してください。配布タグが古い場合は、その版に含まれる手順書を使用し、現在の手順と混ぜないでください。

- `外部実行環境_生成・ビルド・実行手順書.md`
- `ScriptLibrary/BuildSolver/README.md`
- `SolverLibrary/NSE/docs/usage/NSE_BUILD_AND_RUN.md`
- `SolverLibrary/GPE/gp3d/README.md`

## 6. 開発参加者: forkしてクローンする（推奨）

### 6.1 GitHubアカウントを準備する

GitHubアカウントを作成し、メールアドレスを確認済みにしてから、教員へGitHubユーザー名を連絡します。大学・研究室の規則に従って二要素認証を設定してください。以降はブラウザで、教員に連絡したアカウントにログインします。

第5.1節でGitを準備します。WindowsではHTTPSとGit Credential Managerを使用します。Linuxで認証が必要な場合は、計算機の方針に従ってGit Credential ManagerまたはGitHub CLIを設定します。[GitHub公式のHTTPS認証手順](https://docs.github.com/en/get-started/git-basics/caching-your-github-credentials-in-git)

### 6.2 公式リポジトリをforkする

1. ブラウザで[公式リポジトリ](https://github.com/chanken0901/framework)を開き、右上の `Fork` をクリックします。
2. `Owner` で自分のアカウントを選びます。`Repository name` は `framework` のままとし、`Copy the main branch only` を選んで `Create fork` をクリックします。
3. 作成後、URLが `github.com/自分のユーザー名/framework` になっていることを確認します。

`Fork` が使えない場合やリポジトリが見えない場合は、ログイン中のアカウント、招待の受諾状況、アクセス権を担当者に確認します。[GitHub公式のfork手順](https://docs.github.com/en/pull-requests/how-tos/work-with-forks/fork-a-repo)

### 6.3 自分のforkをクローンする

自分のforkのページで `Code` → `HTTPS` を開き、URLをコピーします。次の例の `https://github.com/YOUR_GITHUB_ID/framework.git` を、コピーしたURLに置き換えます。

計算用の `FrameWork` と区別するため、ここでは `FrameWork-dev` に保存します。`git clone` が成功したことを確認してから、そのフォルダに移動します。

```powershell
$cloneParent = Join-Path $env:USERPROFILE 'Research'
New-Item -ItemType Directory -Path $cloneParent -Force
Set-Location -LiteralPath $cloneParent
git clone https://github.com/YOUR_GITHUB_ID/framework.git FrameWork-dev
Set-Location -LiteralPath .\FrameWork-dev
```

Linux（bash）:

```bash
mkdir -p "$HOME/Research"
cd "$HOME/Research"
git clone https://github.com/YOUR_GITHUB_ID/framework.git FrameWork-dev
cd FrameWork-dev
```

保存先にすでに `FrameWork-dev` がある場合は、その中で `git status` と `git remote -v` を実行し、既存の作業コピーを確認します。`Repository not found` が出た場合は、コピーしたHTTPS URLとGitHubアカウントのアクセス権を確認します。

### 6.4 公式リポジトリを`upstream`として登録する

```console
git remote add upstream https://github.com/chanken0901/framework.git
git remote -v
```

期待する表示は概ね次のとおりです。

```text
origin    https://github.com/YOUR_GITHUB_ID/framework.git
upstream  https://github.com/chanken0901/framework.git
```

`origin` は自分のfork、`upstream` は公式リポジトリです。`remote upstream already exists` が出た場合は `git remote get-url upstream` で登録済みのURLを確認します。公式URLと一致すれば、再登録は不要です。

### 6.5 Gitの名前とメールアドレスを設定する

クローンしたフォルダ内で初回だけ実行します。設定はこの作業コピーに適用されます。

```console
git config --local user.name "あなたの氏名またはGitHub表示名"
git config --local user.email "GitHubに登録したメールアドレス"
git config --get user.name
git config --get user.email
```

この名前とメールアドレスは今後のコミットに記録されます。メールアドレスを公開したくない場合は、GitHubの `Settings` → `Emails` に表示される自分の `noreply` アドレスをそのまま使います。[GitHub公式のコミット用メールアドレス設定](https://docs.github.com/en/account-and-profile/how-tos/email-preferences/setting-your-commit-email-address)

### 6.6 初回状態を確認する

```console
git status
git branch --show-current
git remote -v
git log -1 --oneline
```

この時点では`main`にいて、作業ツリーがcleanであることを確認します。

## 7. 書き込み権限を持つ学生: 公式リポジトリをクローンする

教員から公式`framework`リポジトリへの書き込み権限を付与された場合だけ、この方法を使用します。`git clone` が成功したことを確認してからフォルダに移動してください。

```powershell
$cloneParent = Join-Path $env:USERPROFILE 'Research'
New-Item -ItemType Directory -Path $cloneParent -Force
Set-Location -LiteralPath $cloneParent
git clone https://github.com/chanken0901/framework.git FrameWork
Set-Location -LiteralPath .\FrameWork
git remote -v
```

Linux（bash）:

```bash
mkdir -p "$HOME/Research"
cd "$HOME/Research"
git clone https://github.com/chanken0901/framework.git FrameWork
cd FrameWork
git remote -v
```

この場合、`origin`が公式リポジトリです。第6.5節の名前・メールアドレス設定も行います。権限があっても`main`へ直接pushしません。必ず次章の作業ブランチを使用します。

## 8. 日常の標準開発手順

以下はfork運用を基準に説明します。公式リポジトリを直接クローンした人は、第8.1節の同期で `upstream` の代わりに `origin` を使います。それ以降は作業ブランチで同じ流れを使います。

### 8.1 作業開始前に`main`を最新化する

開発用にクローンしたフォルダの直下で端末を開きます。まず `git status` を実行し、`nothing to commit, working tree clean` と表示されることを確認します。`modified` や `Untracked files` が出た場合は第13.4節を確認してください。

次を1行ずつ実行し、エラーが出たら次の行へ進まず第13章を確認します。公式リポジトリを直接クローンした場合は、以下の `upstream` を `origin` に置き換えます。

```console
git fetch upstream --prune
git switch main
git merge --ff-only upstream/main
git log --oneline upstream/main..main
```

最後の行にコミットが表示されなければ、公式の `main` と同じ履歴から作業を始められます。コミットが表示されたら、手元の `main` に独自のコミットがあります。その場で作業ブランチの作成を止め、担当者へ相談してください。

### 8.2 作業ブランチを作る

ブランチ名は半角英数字とハイフンを使います。

```console
git switch -c feature/github-id-short-description
```

以下の例は候補です。作業内容に合う名前を一つだけ選び、3行すべては実行しません。

```console
git switch -c feature/tanaka-add-gpe-test
git switch -c fix/sato-nse-boundary
git switch -c docs/yamada-update-build-guide
```

| 接頭辞 | 用途 |
|---|---|
| `feature/` | 新機能、機能追加 |
| `fix/` | バグ修正 |
| `docs/` | 文書だけの変更 |
| `test/` | テスト追加・修正 |
| `refactor/` | 動作を変えない構造整理 |

### 8.3 ファイルを編集する

編集対象は通常、`ScriptLibrary`、`SolverLibrary`、`docs`内の文書などです。[ファイルの開き方と保存方法](README.md)に従って編集し、`Ctrl+S`で保存してから差分を確認します。計算結果、ビルド生成物、個人用パス、資格情報をリポジトリへ置かないでください。

編集途中でも定期的に状態を確認します。

```console
git status --short
git diff --stat
git diff
```

`git diff`を終了するには`q`を押します。

表示がスクロールする閲覧画面のときに`q`を押します。既に入力待ちへ戻っていれば、`q`の入力は不要です。

### 8.4 必要なテストを実行する

変更範囲に対応するテストを実行します。少なくとも、変更した機能を直接確認できるテストを1つ実行してください。

ScriptLibraryのPythonテスト例:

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

NSE・GPEのビルドやテストは、各READMEと`外部実行環境_生成・ビルド・実行手順書.md`に従います。実行したコマンドと結果はPull Requestへ記載します。

### 8.5 変更ファイルを明示してステージする

最初は`git add -A`や`git add .`を使わず、必要なファイルを明示します。

以下の「変更したファイル.f90」「追加したテスト.f90」は架空の名前です。
`git status --short`に表示された自分の変更ファイルのパスへ置き換えます。
`git diff`の`-`行は変更前、`+`行は変更後です。新規ファイルは通常の`git diff`には出ないため、ステージ後の`git diff --cached`でも確認します。

```console
git add -- .\SolverLibrary\NSE\src\変更したファイル.f90
git add -- .\SolverLibrary\NSE\tests\追加したテスト.f90
git diff --cached --stat
git diff --cached
```

Linux（bash）:

```bash
git add -- ./SolverLibrary/NSE/src/変更したファイル.f90
git add -- ./SolverLibrary/NSE/tests/追加したテスト.f90
git diff --cached --stat
git diff --cached
```

Wordを編集した場合はWordを閉じ、`~$`で始まる一時ファイルが含まれていないことを確認します。

### 8.6 コミットする

```console
git commit -m "NSE境界条件のコーナー処理を修正"
```

良いコミットメッセージは「何を変更したか」が分かります。

- `GPE虚時間発展の時間計測出力を追加`
- `KEEP6精度検証テストを追加`
- `学生向けGit導入手順を更新`

`update`、`fix`、`変更`だけの説明は避けてください。

### 8.7 自分のGitHubへpushする

まず次の2行を実行します。

```console
git branch --show-current
git remote -v
```

1行目に自分の作業ブランチ名が出ることを確認します。表示が `main` または空欄なら、作業ブランチに移動してから確認し直します。2行目の `origin` のpush先は、fork運用なら自分のfork、公式リポジトリの書き込み権限を使う場合は `chanken0901/framework` です。

ここまで確認したら、現在の作業ブランチをpushします。

```console
git push -u origin HEAD
```

Windowsで初めて認証が必要になったときは、Git Credential ManagerからブラウザでGitHubのサインインを進めます。forkを作成したアカウントを選び、求められたら二要素認証を完了します。公開リポジトリのクローンで認証画面が出なかった場合も、push時には認証を求められることがあります。GitHubアカウントのパスワードを端末に入力する方法は使えません。[GitHub公式のHTTPS認証手順](https://docs.github.com/en/get-started/git-basics/caching-your-github-credentials-in-git)

### 8.8 Pull Requestを作る

1. push後に表示されるURLを開くか、GitHubの公式リポジトリで `Compare & pull request` をクリックします。案内が表示されない場合は、公式リポジトリの `Pull requests` → `New pull request` を開きます。
2. fork運用の場合は、必要に応じて `compare across forks` をクリックします。差分の提出先と提出元を次のように選びます。

   | 項目 | 選ぶ内容 |
   |---|---|
   | base repository | `chanken0901/framework` |
   | base branch | `main` |
   | head repository | 自分のfork。公式リポジトリに作業ブランチをpushした場合は `chanken0901/framework` |
   | compare branch | pushした自分の作業ブランチ |

3. 比較画面のコミットとファイル差分を確認します。意図した変更だけが表示されていれば、タイトルと本文を入力します。

Pull Request本文には次を記載します。

- 何を変更したか
- なぜ必要か
- 結果や利用者への影響
- 実行したテストと結果
- 未確認事項や制約

準備ができたら `Create pull request` をクリックし、作成後のURLを控えます。開発途中ならドロップダウンから `Create draft pull request` を選び、レビューを依頼できる状態になったら `Ready for review` に変更します。[GitHub公式のforkからのPR作成手順](https://docs.github.com/en/pull-requests/how-tos/create-pull-requests/creating-a-pull-request-from-a-fork)

## 9. レビュー中の修正

レビューコメントに対応するときは、同じ作業ブランチで修正します。

```console
git switch feature/github-id-short-description
git status
```

修正、テスト、ステージ、コミット、pushを繰り返します。

```console
git add -- path/to/changed-file
git diff --cached
git commit -m "レビュー指摘に基づき入力検証を追加"
git push
```

同じPull Requestが自動的に更新されます。新しいPull Requestを作り直す必要はありません。

## 10. Pull Requestがマージされた後

GitHubでPRが `Merged` と表示され、手元に未コミットの変更がないことを確認します。

### 10.1 fork運用

第8.1節で手元の `main` を公式の `upstream/main` に同期します。新しい作業を始めるときは、同期した `main` から別の作業ブランチを作ります。

### 10.2 公式リポジトリを直接クローンした場合

第8.1節の `upstream` を `origin` に読み替えて手元の `main` を同期します。

### 10.3 作業ブランチを整理する

作業ブランチが不要になり、`main` に切り替えている場合は、次のブランチ名を実際の作業ブランチ名に置き換えて削除できます。

```console
git branch -d feature/github-id-short-description
```

GitHub上で複数コミットを1件にまとめて取り込むSquash mergeでは、Gitが作業ブランチの削除を拒否する場合があります。その場合は作業ブランチを残して構いません。GitHub上で自分のforkの作業ブランチを整理する場合は、PRの `Merged` 表示と削除対象名を確認してください。

## 11. 計算データとソースコードを分ける

GitHubへ登録するもの:

- Fortran、CUDA、Pythonなどのソース
- CMake、YAML、JSONなどの設定
- 小さなテスト入力と期待値
- README、仕様書、手順書

GitHubへ登録しないもの:

- `build/`、CMake生成物、`*.o`、`*.mod`、`*.exe`
- `__pycache__/`、`*.pyc`
- SLF、VTI、PVD、checkpoint、計算結果
- 大容量ログ、動画、画像列
- 個人の絶対パスを含むローカル設定
- パスワード、トークン、秘密鍵

計算ケースと結果は、RunEnvironmentで作った外部実行環境または研究データ用ストレージへ保存します。NAS上の共有ミラーをGitの作業コピーとして使用しません。

## 12. 複数PC・計算サーバーで使う

各PCやサーバーに個別にクローンし、GitHubを介して同期します。PC AのフォルダをPC Bへ上書きコピーして履歴を同期しないでください。

作業開始時は第8.1節に従い、手元の `main` を公式リポジトリと同期します。

作業終了時は `git status --short` で残っている変更を確認します。別の端末に作業を引き継ぐ場合は、第8.7節に従って自分の作業ブランチをpushします。

未pushの作業を別PCへ引き継ぐ場合は、作業ブランチをGitHubへpushしてから別PCで取得します。

```console
git fetch origin --prune
git switch --track origin/feature/github-id-short-description
```

## 13. よくある問題と対処

### 13.1 `destination path already exists`

クローン先がすでに存在します。既存フォルダを削除せず、まず確認します。

```powershell
$frameworkRoot = Read-Host '既存のFrameWorkフォルダの絶対パス'
Get-ChildItem -LiteralPath $frameworkRoot -Force
git -C "$frameworkRoot" status
git -C "$frameworkRoot" remote -v
```

Linux（bash）:

```bash
read -r -p '既存のFrameWorkフォルダの絶対パス: ' framework_root
ls -la -- "$framework_root"
git -C "$framework_root" status
git -C "$framework_root" remote -v
```

既存フォルダが必要か分からない場合は、教員または管理者へ確認してください。

### 13.2 `not a git repository`

現在位置がクローンしたFrameWork内ではありません。

```powershell
Set-Location -LiteralPath (Read-Host 'FrameWorkの保存先の絶対パス')
git rev-parse --show-toplevel
```

Linux（bash）:

```bash
read -r -p 'FrameWorkの保存先の絶対パス: ' framework_root
cd -- "$framework_root"
git rev-parse --show-toplevel
```

### 13.3 `detached HEAD`

安定版タグを使用中なら正常です。計算用cloneをそのまま開発用へ変更せず、第6章に従って自分のforkから開発用cloneを用意する方法が安全です。

開発用の作業コピーで一時的にtagを確認していただけなら、未記録の変更がないことを確認し、第8.1節で `main` に戻ります。

### 13.4 変更が残っていて更新できない

```console
git status --short
git diff
```

正式な変更なら作業ブランチで先にコミットします。作業途中なら一時退避できます。
以下は**既に作業ブランチにいる場合**の手順です。まず`git branch --show-current`で名前を控えます。公式リポジトリを直接クローンした場合は、コマンド中の `upstream` を `origin` に置き換えます。
`main`または空欄の場合はこの例を続けず、担当者に変更の保存先を確認してください。

```console
git stash push -u -m "main更新前の一時退避"
git fetch upstream --prune
git switch main
git merge --ff-only upstream/main
git switch feature/github-id-short-description
git stash pop
```

`feature/github-id-short-description`は控えた元の作業ブランチ名に置き換えます。
更新が失敗したらその場で止めます。更新できた場合も、**元の作業ブランチへ戻ってから**`stash pop`で編集を戻します。
これは共有`main`を更新する手順で、作業ブランチへ最新変更を統合する操作は含みません。
`stash pop`で競合した場合は、自動削除や強制復元を行わず、`git status`に表示されたファイルを確認します。

### 13.5 `non-fast-forward`でpushできない

同じブランチがGitHub側で更新されています。force pushせず、次を保存して管理者へ相談します。

```console
git status
git log --oneline --graph --decorate --all -20
git remote -v
```

### 13.6 マージ競合が発生した

```console
git status
```

競合ファイル内の`<<<<<<<`、`=======`、`>>>>>>>`を確認し、残す内容を手作業で決めます。解決後に次を実行します。

```console
git add -- path/to/resolved-file
git status
git commit
git push
```

両方の意味を理解できない場合は、その場で止めてレビュー担当者へ相談してください。

### 13.7 `detected dubious ownership`

NASや別ユーザー所有のコピーを操作していないか確認します。正しいローカルcloneであることを確認した場合だけ、エラーに表示された正確なパスを入力して登録します。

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

### 13.8 誤ってファイルを変更した

未コミット変更を破棄する操作は元に戻せない場合があります。まず差分を確認します。

```console
git diff -- path/to/file
```

内容を確実に破棄してよい場合だけ実行します。

```console
git restore -- path/to/file
```

`git reset --hard`や`git clean -fd`を通常作業で使用しないでください。

### 13.9 大容量ファイルが含まれた

コミット前ならステージだけ解除します。

```console
git restore --staged -- path/to/large-file
git status --short
```

計算結果をリポジトリ外へ移し、必要なら`.gitignore`追加をPull Requestで提案します。すでにpushした場合は自分で履歴を書き換えず、管理者へ連絡してください。

## 14. 禁止事項

- 公式リポジトリの `main` への直接push
- `git push --force`および`git push -f`
- 理由を確認しない`git reset --hard`
- 理由を確認しない`git clean -fd`
- 競合時に片方を機械的に上書きすること
- 旧`ScriptLibrary.git`または旧`SolverLibrary.git`への新規開発push
- `migrate_to_monorepo.ps1`の再実行
- NASや共有フォルダ上での直接開発
- パスワード、トークン、秘密鍵、個人情報のコミット
- 計算結果やビルド生成物のコミット

## 15. 初回導入チェックリスト

- [ ] Gitのバージョンを確認した
- [ ] 正式な`framework`または自分のforkをクローンした
- [ ] `ScriptLibrary`と`SolverLibrary`が同じclone内にある
- [ ] fork利用者は`upstream`を登録した
- [ ] `git status`がcleanである
- [ ] Gitの名前とメールアドレスを設定した
- [ ] 作業ブランチを作成した
- [ ] 計算結果をリポジトリ外へ保存する場所を決めた
- [ ] ビルド・実行手順書を確認した
- [ ] Pull Requestの提出先が`chanken0901/framework`の`main`であることを確認した

## 16. 日常作業の最短手順

作業に慣れたら、次の順番で進めます。コマンドは1行ずつ実行し、エラーが出たら止めます。

1. 開発用の作業コピーで第8.1節の同期と確認を行います。
2. 作業名に合わせてブランチ名を置き換え、`git switch -c feature/github-id-short-description` でブランチを作ります。
3. 編集とテストの後、`git status --short` と `git diff` で差分を確認します。
4. `git add -- path/to/changed-file` で提出するファイルを選び、`git diff --cached` でコミット対象を確認します。`git commit -m "具体的な変更内容"` で履歴に記録します。
5. 第8.7節の作業ブランチ名とpush先の確認を行い、`git push -u origin HEAD` を実行します。
6. 第8.8節のとおり、GitHubで公式リポジトリの `main` 宛てにPull Requestを作成します。

## 17. 困ったときに提出する情報

相談時はスクリーンショットだけでなく、次の出力をテキストで提出してください。パスワードやトークンが表示されていないことを確認します。

```console
git status
git branch -vv
git remote -v
git log --oneline --graph --decorate --all -20
git --version
```

あわせて、実行したコマンド、期待した結果、実際の結果、使用OS、対象ブランチを伝えてください。

## 18. 公式参考資料

- [Git for Windowsのダウンロード](https://git-scm.com/install/windows)
- [GitHubでリポジトリをクローンする](https://docs.github.com/en/repositories/creating-and-managing-repositories/cloning-a-repository)
- [GitHubでforkを作成する](https://docs.github.com/en/pull-requests/how-tos/work-with-forks/fork-a-repo)
- [GitHub認証の概要](https://docs.github.com/en/authentication/keeping-your-account-and-data-secure/about-authentication-to-github)
- [GitHubでHTTPS認証を設定する](https://docs.github.com/en/get-started/git-basics/caching-your-github-credentials-in-git)
- [forkからPull Requestを作る](https://docs.github.com/en/pull-requests/how-tos/create-pull-requests/creating-a-pull-request-from-a-fork)
