# 学生向け Git と GitHub の導入手順書

更新日：2026年11月25日

Git と GitHub を初めて使う学生向けの手順書です。Windows 11 の PowerShell と Web ブラウザーを使い、自分の非公開リポジトリを作成して、ファイルの変更を Pull Request で取り込みます。最初から読み進めれば、他の手順書や既存のプロジェクトは必要ありません。macOS・Linux の準備方法は末尾にあります。

## 1. Git と GitHub でできること

**Git** は PC 上でファイルの変更を記録するツールです。**GitHub** はその履歴をオンラインで保管・共有し、変更を確認できるサービスです。Git に記録する名前・メールアドレスと、GitHub にログインするための認証は、別の設定です。

```mermaid
flowchart LR
  A["GitHub で練習リポジトリを作る"] -->|"clone：PC にコピー"| B["PC の作業ブランチで編集"]
  B -->|"add → commit：変更を記録"| C["PC 内のコミット"]
  C -->|"push：変更を送る"| D["GitHub の作業ブランチ"]
  D -->|"Pull Request → Merge：変更を取り込む"| E["GitHub の main"]
  E -->|"pull：更新を取得"| F["PC の main"]
```

ブラウザーでリポジトリを作成し、端末で clone → 編集 → commit → push を行います。その後、ブラウザーで Pull Request（PR）を作成・マージし、端末で更新を取得します。

## 2. Windows に Git をインストールする

1. Windows の「設定」→「システム」→「バージョン情報」を開き、「システムの種類」を確認します。
2. [Git for Windows の公式ページ](https://git-scm.com/install/windows)で **Standalone Installer** を選びます。x64 ベースの PC は **x64 Setup**、ARM ベースの PC は **ARM64 Setup** を使います。
3. ダウンロードしたインストーラーを開きます。PATH の選択肢は **Git from the command line and also from 3rd-party software** を選ぶと PowerShell から Git を使えます。資格情報ヘルパーの選択画面では **Git Credential Manager** を選びます。その他は授業や学内端末の指定がなければ既定値で進めます。
4. インストール完了後、起動中の PowerShell や VS Code を閉じ、スタートメニューから PowerShell を開き直します。次を上から1行ずつ実行します。

   ```powershell
   git --version
   git credential-manager --version
   ```

**確認**　1行目に Git、2行目に Git Credential Manager（GCM）のバージョンが表示されます。Git for Windows が導入済みなら、公式ページで最新版を確認してから更新できます。標準インストーラーで入れた環境では `git update-git-for-windows` でも更新を確認できます。[Git for Windows の更新方法](https://gitforwindows.org/faq.html#how-do-i-update-git-for-windows-upon-new-releases)

この手順書のコード欄では、`powershell` と表示する例は Windows の PowerShell 用です。`console` の例は Git の共通コマンドです。コマンドは1行ずつ実行し、エラーが出たら次の行に進む前に9章を確認してください。

## 3. GitHub アカウントを準備する

1. アカウントがなければ [GitHub のサインアップ画面](https://github.com/signup)を開きます。画面の案内に従ってアカウントを作り、届いたメールでメールアドレスを確認します。アカウントがある場合はそのアカウントでログインします。
2. ログイン後、右上のプロフィール画像を押し、表示されるユーザー名を確認します。学校から利用アカウントを指定されている場合は、その案内に従います。
3. **Settings → Password and authentication → Enable two-factor authentication** を開きます。画面の案内に従って認証アプリで QR コードを読み取り、表示された6桁のコードを入力します。復旧コードを安全な場所に保管します。設定済みの場合はそのまま次へ進みます。
4. コミットに個人のメールアドレスを載せたくない場合は、**Settings → Emails** の **Keep my email addresses private** を有効にし、表示された GitHub の `noreply` アドレスを控えます。5章で Git に設定します。

**確認**　GitHub のプロフィールメニューで自分のユーザー名が表示されます。ユーザー名やコミットに使う名前は他の利用者から見える場合があります。授業の命名方針を確認してください。

公式資料　[GitHub アカウントの作成](https://docs.github.com/en/account-and-profile/how-tos/account-management/creating-an-account-on-github) ／ [二要素認証の設定](https://docs.github.com/en/authentication/securing-your-account-with-two-factor-authentication-2fa/configuring-two-factor-authentication) ／ [コミット用メールアドレスの設定](https://docs.github.com/en/account-and-profile/how-tos/email-preferences/setting-your-commit-email-address)

## 4. GitHub に練習用リポジトリを作る

リポジトリは、ファイルとその変更履歴をまとめる場所です。この練習では GitHub 側を先に作成し、PC にコピーします。

1. GitHub 右上の **＋ → New repository** を選びます。
2. **Owner** は自分のアカウント、**Repository name** は `git-practice` にします。同名のリポジトリがある場合は、未使用の名前を選び、この後に使う名前もそろえます。
3. 公開範囲は **Private** を選びます。自分と、アクセスを許可された利用者が閲覧できます。練習にはサンプル文だけを使います。
4. **Add a README file** を有効にして **Create repository** を押します。README を作ると最初のコミットと既定ブランチができ、すぐにクローンできます。
5. 作成したリポジトリで **Code → HTTPS** を選び、コピーのアイコンを押します。URL は `https://github.com/ユーザー名/git-practice.git` の形式です。画面のブランチ選択欄も確認します。本書では既定ブランチを `main` とします。別の名前が表示されている場合は、5～9章で表示やコマンドに出てくる `main` をその名前に読み替えます。

**確認**　自分のユーザー名と `git-practice`、**Private** の表示、ファイル一覧の `README.md` が確認できれば準備完了です。[GitHub でリポジトリを作る](https://docs.github.com/en/repositories/creating-and-managing-repositories/creating-a-new-repository)

## 5. PC にクローンして認証と名前の設定を行う

### リポジトリをクローンする

空きがあるローカルフォルダーにクローンします。次の例ではホームフォルダー内に `git-practice` を作ります。すでに同名のフォルダーがある場合は、別のクローン先を指定し、移動先の名前もそろえます。

```powershell
Set-Location -LiteralPath $HOME
$practiceUrl = Read-Host 'GitHub の Code → HTTPS でコピーした URL'
git clone $practiceUrl git-practice
```

`Read-Host` の行で入力を求められたら、4章でコピーした HTTPS URL を貼り付けて `Enter` を押します。非公開リポジトリへのアクセスで認証が必要になると、GCM がブラウザーでのサインインを案内します。リポジトリを作ったアカウントでログインし、求められた場合は認証アプリなどで確認します。認証がすでに済んでいる環境では、ブラウザーが開かない場合があります。

GCM が認証を処理するため、この手順でトークンを手作業で発行する必要はありません。GitHub のアカウントパスワードは Git の HTTPS 認証には使えません。URL にはユーザー名とリポジトリ名だけを含む、**Code → HTTPS** のコピーを使ってください。[GitHub の HTTPS 認証と GCM](https://docs.github.com/en/get-started/git-basics/caching-your-github-credentials-in-git)

クローンに成功したら、次を実行します。

```powershell
Set-Location -LiteralPath .\git-practice
git status
git remote -v
```

**確認**　`git status` に `On branch main` と `working tree clean` が表示されます。`git remote -v` の `origin` の横に、自分の練習リポジトリの URL が表示されます。`origin` は接続先に付いた名前です。

### コミットに記録する名前を設定する

練習フォルダー直下で実行します。1・2行目の例を、自分の名前と GitHub で確認したメールアドレスに置き換えてください。`--local` の設定はこのクローンで使われます。`--global` を指定すると、その PC のユーザーアカウントが使うほかのリポジトリにも適用されます。

```console
git config --local user.name "Your Name"
git config --local user.email "YOUR_COMMIT_EMAIL"
git config --get user.name
git config --get user.email
```

**確認**　最後の2行に、設定した名前とメールアドレスが表示されます。メールアドレスを非公開にする場合は、3章で控えた `noreply` アドレスを使います。

## 6. 作業ブランチを作り、変更をコミットする

ブランチは、ある時点の履歴を起点に独立して作業を続けるためのものです。`main` から作業用の `docs/first-note` を作ります。

```console
git switch -c docs/first-note
git branch --show-current
```

`docs/first-note` と表示されたら、VS Code やメモ帳などで練習フォルダーに `notes.md` を作り、次を保存します。メモ帳ではファイル名の末尾が `.md.txt` にならないよう「ファイルの種類」を **すべてのファイル** にします。

```markdown
# Git 練習ノート

このファイルは最初の Pull Request の練習用です。
```

`git status --short` を実行します。新しい `notes.md` は `?? notes.md` と表示されます。次の1行目でそのファイルをステージし、2行目でコミットに入る内容を表示します。意図した内容だけが表示されたら3行目を実行します。

```console
git add -- notes.md
git diff --cached
git commit -m "練習ノートを追加"
git status
git log -1 --oneline
```

**確認**　`git status` に `working tree clean`、最後の行にコミット ID とメッセージが表示されます。`add` は次のコミットに入れる変更を選び、`commit` はその変更を PC の履歴に記録します。差分表示が `END` で止まったら `Q` キーを押して端末へ戻ります。

## 7. GitHub に push して Pull Request を作る

1. まず次を実行します。作業ブランチ名が `docs/first-note`、`origin` が自分の練習リポジトリであることを確認します。

   ```console
   git branch --show-current
   git remote -v
   ```

2. 作業ブランチを GitHub に送ります。`-u` は次回以降の送信先として、このリモートブランチを記録します。認証が必要になったら5章と同じアカウントを使います。

   ```console
   git push -u origin docs/first-note
   ```

3. ブラウザーで自分の練習リポジトリを開き直し、**Compare & pull request** を押します。表示されなければ **Pull requests → New pull request** を選びます。
4. **base**（取り込み先）が `main`、**compare**（変更元）が `docs/first-note` であることを確認します。タイトルに「練習ノートを追加」、説明に「notes.md を1ファイル追加したことを確認」と入力し、**Create pull request** を押します。
5. 作成した PR の **Files changed** を開き、`notes.md` だけが追加されていることを確認します。この練習では自分が所有するリポジトリなので、**Conversation** に戻り、**Merge pull request → Confirm merge** で取り込めます。共同作業では、そのリポジトリのレビュー手順に従います。

**確認**　PR に **Merged** と表示されれば、GitHub 上の `main` に変更が取り込まれています。[Pull Request の作成](https://docs.github.com/en/pull-requests/how-tos/create-pull-requests/creating-a-pull-request) ／ [Pull Request のマージ](https://docs.github.com/en/pull-requests/how-tos/merge-and-close-pull-requests/merging-a-pull-request)

## 8. PC にマージ結果を取り込む

練習フォルダーの端末で、まず `git status` を実行します。`working tree clean` を確認し、次を1行ずつ実行します。`--ff-only` は、手元の履歴が枝分かれしているときに自動マージを行わず停止する指定です。

```console
git switch main
git pull --ff-only origin main
git status
git log --oneline -3
```

**完了の目印**　PC の `main` に `notes.md` が表示され、GitHub の `main` でも同じファイルを確認できます。これで、変更を PC から GitHub に送って確認し、取り込んだ版を PC に戻す一連の操作が完了です。

## 9. うまくいかないとき

| 表示・状態 | 最初に確認すること |
|---|---|
| `git` が認識されない | PowerShell をすべて閉じて開き直し、`where.exe git` を実行します。見つからなければ2章の PATH の選択を確認します。 |
| `git credential-manager` が見つからない | Git for Windows の GCM を含むセットアップか確認します。`where.exe git` に別の Git が先に出る場合は、PATH の順番を担当者に確認します。 |
| `Repository not found`、`403`、認証の失敗 | **Code → HTTPS** の URL を確認します。GitHub にアクセスするブラウザーと認証画面の両方で、リポジトリを作成したアカウントを選びます。 |
| `destination path ... already exists` | クローン先がすでに存在します。既存フォルダーの内容を確認し、別の名前を指定してクローンします。 |
| `not a git repository` | 練習用にクローンしたフォルダーに移動します。`git rev-parse --show-toplevel` で作業場所を確認できます。 |
| `Author identity unknown` | 5章の名前・メールアドレスを設定し、もう一度コミットします。 |
| `notes.md` が見つからない | 保存先と拡張子を確認します。PowerShell の `Get-ChildItem -Name` で `notes.md.txt` になっていないかを調べます。 |
| PR に差分が表示されない | 作業ブランチを push したか、**base** が `main` で **compare** が作業ブランチか確認します。 |
| `non-fast-forward` や `Not possible to fast-forward` | `git status` と `git branch -vv` で現在のブランチと追跡先を確認します。手元と GitHub の変更を残したまま、担当教員に状況を伝えます。 |

相談するときは、止まった章、実行したコマンド、エラー全文、`git --version` の結果を伝えます。パスワード、トークン、復旧コードは共有しません。

## 補足　macOS と Linux で始める場合

Git は使っている OS に合わせて導入し、端末で `git --version` を確認します。HTTPS 認証には [GitHub CLI](https://cli.github.com/) を導入し、`gh auth login` を実行する方法があります。**GitHub.com → HTTPS** を選び、Git 操作を GitHub の認証情報で認証するか聞かれたら **Yes** を選び、ブラウザーで認証します。学校の共用機では管理者の指示に従ってください。

5章の PowerShell のクローン手順は、端末で次のように置き換えます。下記の `YOUR_GITHUB_ID` とリポジトリ名を実際の **Code → HTTPS** の URL に合わせてください。クローンに成功してから次の行へ進みます。それ以降の Git コマンドは共通です。

```bash
cd "$HOME"
git clone https://github.com/YOUR_GITHUB_ID/git-practice.git git-practice
cd git-practice
git status
git remote -v
```

公式資料　[macOS への Git の導入](https://git-scm.com/install/mac) ／ [Linux への Git の導入](https://git-scm.com/install/linux) ／ [GitHub CLI を使った HTTPS 認証](https://docs.github.com/en/get-started/git-basics/caching-your-github-credentials-in-git)
