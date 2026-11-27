# 学生向け FrameWork の取得と個人 Git 管理手順書

更新日：2026年11月25日

公式の FrameWork を自分の GitHub アカウントに **fork** し、その fork を自分の PC に **クローン**します。自分の変更は作業ブランチに記録して、自分の GitHub に保存できます。公式版の更新も引き続き取り込めます。

Windows 11 の PowerShell を使います。Git と GitHub の準備がまだの場合は、[学生向け Git と GitHub の導入手順書](学生向け_Git_GitHub導入手順書.md)のインストール・認証の手順を先に行います。

## 1. 公式版と自分の作業コピーの関係

```mermaid
flowchart LR
    A["FrameWork の公式 GitHub"] -->|"Web で Fork"| B["自分の GitHub の fork"]
    B -->|"clone／origin"| C["自分の PC の FrameWork-dev"]
    A -->|"fetch／upstream"| C
    C -->|"作業ブランチを push／origin"| B
```

| 名前 | 指すもの | いつ使うか |
|---|---|---|
| `upstream` | 公式の `chanken0901/framework` | 公式の更新を取得するとき |
| `origin` | 自分の GitHub アカウントに作った fork | 最初に PC へクローンするとき、自分の変更を送るとき |
| `FrameWork-dev` | PC 上の作業フォルダー | ファイルの編集、差分の確認、コミットをするとき |

**fork** は GitHub 上にコピーを作る操作、**クローン**はファイルと Git の履歴を PC に取得する操作です。すでに FrameWork のフォルダーがある場合は、そちらを残したまま、6章で状況を確認します。

## 2. GitHub 上に自分の fork を作る

1. GitHub にログインし、[公式の FrameWork リポジトリ](https://github.com/chanken0901/framework)を開きます。リポジトリの所有者と名前が **chanken0901 / framework** であることを確認します。
2. 右上の **Fork** を選び、**Owner** に自分の GitHub アカウントを選びます。名前は `framework` のままで構いません。練習は `main` だけで進められるので、**Copy the main branch only** が表示された場合は選択したままで構いません。
3. **Create fork** を押します。すでに自分の fork がある場合は、その fork の画面を開きます。
4. 自分のアカウント名の下に `framework` があり、**forked from chanken0901/framework** と表示されることを確認します。その画面で **Code → HTTPS** を開き、URL をコピーします。

> 公式の FrameWork は公開リポジトリです。自分の fork と、そこへ push した作業ブランチも公開されます。公開できない作業は PC 内の Git で管理し、GitHub に非公開で保存する必要がある場合は、送信前に担当教員へ保管先を確認してください。Fork が表示されない場合も、担当教員へ確認します。

公式資料　[リポジトリの fork 手順](https://docs.github.com/en/pull-requests/how-tos/work-with-forks/fork-a-repo) ／ [fork の公開範囲と権限](https://docs.github.com/en/pull-requests/reference/forks)

## 3. 自分の fork を PC にクローンする

### 保存場所を決めてクローンする

スタートメニューで PowerShell を開き、次を1行ずつ実行します。例ではホームフォルダーの下に `Research` を作ります。

```powershell
$frameworkParent = Join-Path $HOME 'Research'
New-Item -ItemType Directory -Path $frameworkParent -Force | Out-Null
Set-Location -LiteralPath $frameworkParent
Test-Path -LiteralPath .\FrameWork-dev
```

最後が `False` なら下に進みます。`True` の場合は、6章を参照するか、これから使うフォルダー名を `FrameWork-dev2` などに変え、以下のクローン先と移動先の両方に同じ名前を使います。

```powershell
$forkUrl = Read-Host '自分の fork の HTTPS URL を貼り付けてください'
git clone $forkUrl FrameWork-dev
```

入力待ちになったら、2章でコピーした **自分の fork の URL** を貼り付けます。通常は `https://github.com/自分のユーザー名/framework.git` の形式です。認証画面が開いたら、fork を作ったアカウントでログインします。クローンに成功したら、作業フォルダーに移動します。

```powershell
Set-Location -LiteralPath .\FrameWork-dev
git status
git remote -v
```

**確認**　`git status` に現在のブランチが表示され、`origin` の fetch と push の URL に自分のアカウント名が含まれています。VS Code を使う場合は「ファイル」→「フォルダーを開く」で `FrameWork-dev` を選びます。

### 公式の更新元を登録する

作業フォルダーの PowerShell で次を実行します。すでに `upstream` がある場合は、追加せず先に `git remote get-url upstream` で接続先を確認します。

```console
git remote add upstream https://github.com/chanken0901/framework.git
git remote -v
```

**確認**　`origin` は自分の fork、`upstream` は公式の `chanken0901/framework` を指します。接続先の設定はクローンごとに保存されます。

### コミットする名前とメールアドレスを確認する

作業フォルダーで次を実行します。ほかのリポジトリを使っていた場合でも、このクローンで使われる値を確認できます。

```console
git config --get user.name
git config --get user.email
```

空欄または別の値が表示されたときは、以下の例を自分の名前と GitHub に登録しているコミット用メールアドレスに置き換えます。メールを非公開にしたい場合は、GitHub の **Settings → Emails** に表示される自分の `noreply` アドレスを使います。

```console
git config --local user.name "Your Name"
git config --local user.email "YOUR_COMMIT_EMAIL"
```

公式資料　[GitHub リポジトリのクローン](https://docs.github.com/en/repositories/creating-and-managing-repositories/cloning-a-repository) ／ [コミット用メールの設定](https://docs.github.com/en/account-and-profile/how-tos/email-preferences/setting-your-commit-email-address)

## 4. 編集を始める前に公式版の更新を取得する

1. 作業フォルダーで `git status --short` を実行します。出力が空であれば次に進みます。ファイルが表示された場合は、どのブランチの変更かを確認し、作業ブランチに保存するなどしてから再開します。
2. 次を1行ずつ実行します。どれかが失敗したら、次の行に進まず7章を確認します。

   ```console
   git fetch upstream --prune
   git switch main
   git merge --ff-only upstream/main
   git log --oneline upstream/main..main
   ```

3. 最後の行の出力が空なら、公式の `main` と同じ履歴から作業を始められます。コミットが表示された場合は、手元の `main` に独自のコミットがあります。内容を残したまま担当教員に相談してください。

ここまでで **PC の `main`** が更新されます。自分の GitHub の `main` も更新したい場合は、fork のページの **Sync fork → Update branch** を使えます。競合の表示が出た場合は内容を確認してください。普段は5章で作業ブランチを push すれば、自分の変更を GitHub に保存できます。

公式資料　[fork を同期する](https://docs.github.com/en/pull-requests/how-tos/work-with-forks/syncing-a-fork)

## 5. 作業ブランチに変更を保存して自分の GitHub に送る

### ブランチを作って編集する

4章の確認を済ませてから、自分の PC で次を実行します。ここでは練習用に `docs/first-framework-note` を使います。実際の作業では、目的が分かる名前を選んでください。

```console
git switch -c docs/first-framework-note
git branch --show-current
```

`docs/first-framework-note` が表示されたら、VS Code などで `docs/personal-work-note.md` を作り、たとえば次の1行を保存します。公開されても差し支えない練習用の文を使います。

```markdown
FrameWork の取得と Git の動作確認を行いました。
```

### 変更内容を確認してコミットする

```console
git status --short
git add -- docs/personal-work-note.md
git diff --cached
```

`git status --short` に対象ファイルが出ることを確認してから `git add` を実行します。最後のコマンドで、コミットに入る内容を確認します。結果の末尾で画面が止まった場合は `Q` キーで戻ります。意図したファイルと内容だけであれば次を実行します。

```console
git commit -m "FrameWork の作業メモを追加"
git log -1 --oneline
```

実際の作業でも、`git add -- ファイル名` で変更したものを指定します。計算結果、ビルド生成物、資格情報、個人用の設定ファイルは含めず、必要なデータはリポジトリ外に保存します。

### 自分の fork に push して確認する

```console
git branch --show-current
git remote get-url --push origin
```

作業ブランチ名と、自分の fork の URL が表示されることを確認したら、次を実行します。

```console
git push -u origin docs/first-framework-note
```

**確認**　ブラウザーで自分の fork を開き、ブランチ選択欄で `docs/first-framework-note` を選びます。`docs/personal-work-note.md` とコミットが見えれば完了です。同じブランチで次の修正をコミットした場合は、`git push` で続けて送れます。

公式に取り込んでほしい変更ができたときは、Pull Request を作成します。取り込み先（base）は `chanken0901/framework` の `main`、変更元（compare）は自分の fork の作業ブランチです。今回の動作確認用ファイルは、自分の fork 上で確認すれば完了です。[fork から Pull Request を作成する](https://docs.github.com/en/pull-requests/how-tos/create-pull-requests/creating-a-pull-request-from-a-fork)

## 6. すでに FrameWork や練習用リポジトリがある場合

既存のフォルダーを開いて、次を実行します。最初の行に表示されたパスが対象の FrameWork のルートであることを確認してから、2行目を実行します。上位の別リポジトリのパスが表示されることもあります。

```console
git rev-parse --show-toplevel
git remote -v
```

| 手元の状態 | 進め方 |
|---|---|
| 自分の fork をすでにクローンした | 既存の作業フォルダーを使います。`origin` が自分の fork であることを確認し、3章に従って不足している初期設定を行います。 |
| ZIP を展開したコピー、または公式版を直接クローンしたフォルダーがある | 既存フォルダーを残し、空いているフォルダー名へ自分の fork をクローンします。新しい作業ブランチを作り、移したい変更だけをファイル単位で反映して、差分を確認します。 |
| 既存の FrameWork の作業ブランチに残したいコミットがある | 既存フォルダーとブランチを保持します。ファイルを移す方法では元のコミット履歴を移すには別の操作が必要なため、履歴も引き継ぐ場合は、ブランチ名と `git remote -v` の結果を担当教員に伝え、移行方法を確認します。 |
| Git の練習用リポジトリがある | 練習用フォルダーと同じ階層などに、別のクローン先を作ります。GitHub にも、練習用とは別に FrameWork の fork ができます。 |

古いコピーから編集を移す場合は、フォルダーごとの上書きを避け、必要なソースや文書だけを移します。隠しフォルダー `.git`、生成物、計算結果をコピーしません。移す前のフォルダーは、差分の確認と必要な保存が済むまで手元に残します。

## 7. うまくいかないとき

| 表示・状態 | 確認すること |
|---|---|
| `Repository not found`、`403`、認証の失敗 | URL と GitHub のログイン先を確認します。クローンと push の接続先は自分の fork です。公式リポジトリを開けない場合はアクセス権を確認します。 |
| `remote upstream already exists` | `git remote get-url upstream` を実行します。公式 URL なら追加設定は済んでいます。異なる URL が表示されたら、既存の設定を控えて担当教員に確認します。 |
| `not a git repository` | クローンが完了し、作業フォルダーを開いているか確認します。 |
| `non-fast-forward` や `Not possible to fast-forward` | `git status` と `git branch -vv` を確認します。別端末で作業した変更があることもあります。履歴を残したまま担当教員に相談します。 |

相談時は、止まった章、実行したコマンド、エラー全文、`git status -sb` の結果を伝えてください。パスワード、トークン、復旧コードは共有しません。
