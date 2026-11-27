# 学生向け Fortran と Python の環境構築手順書

Windows 11（x64）でのインストールから VS Code での実行確認まで

## 1　はじめに

この手順書では gfortran で Fortran のソースコードをコンパイルし、Python 3 で Python のスクリプトを実行します。どちらも Visual Studio Code（以下 VS Code）でファイルを編集し、結果をターミナルで確認します。

### 作業前に確認する

1. Windows の「設定」→「システム」→「バージョン情報」を開き、「システムの種類」が **x64 ベース プロセッサ**であることを確認します。
2. インターネットにつながる状態で始めます。学校の端末でインストールが制限されている場合は、担当教員に導入方法を確認してください。
3. 授業で Python のバージョンが指定されている場合は、そのバージョンを使います。gfortran や Python を導入済みの場合は、各章の確認コマンドから始められます。

### 作業の順番

- **2～3章　gfortran**　MSYS2 でインストールし、Windows の PowerShell から呼び出せるようにします。
- **4章　VS Code**　本体を入れ、Modern Fortran と Python の拡張機能を有効にします。
- **5章　Fortran**　`hello.f90` を作り、コンパイルしてから `hello.exe` を実行します。
- **6～7章　Python**　Python 3 を入れ、練習フォルダー用の仮想環境を作り、`hello.py` を実行します。
- **8章以降　確認と補足**　つまずいたときの確認先と、Fortran の入力補完・ビルド設定を掲載しています。

### コマンドの入力先

- **MSYS2 UCRT64**　2章の `pacman` を実行する端末です。
- **Windows PowerShell**　スタートメニューから開きます。3章の PATH 確認と6章の Python 導入に使います。
- **VS Code の PowerShell**　VS Code 内の「ターミナル」パネルです。5章と7章で使います。

コード欄のコマンドは、指定された端末に1行ずつ貼り付け、`Enter` を押します。図は操作イメージです。画面の配置やボタン名は、表示言語やバージョンで変わることがあります。

## 2　MSYS2 で gfortran をインストールする

1. [MSYS2 公式サイト](https://www.msys2.org/)を開き、**x86_64** 用インストーラーをダウンロードします。ファイルを開き、インストール先を標準の `C:\msys64` にして、画面の指示に従います。
2. Windows のスタートメニューで「MSYS2 UCRT64」を検索して開きます。端末の入力行に **UCRT64** と表示されることを確認します。

![MSYS2 UCRT64 を開き、更新、gfortran の導入、バージョン確認を順に行う図](fortran-python-images/01-msys2-ucrt64.png)

*図1　MSYS2 UCRT64 で更新とインストールを行う*

3. 次のコマンドで MSYS2 全体を更新します。確認が出たら内容を読み、`Y` を入力して `Enter` を押します。更新で端末が閉じた場合は「MSYS2 UCRT64」を開き直し、同じコマンドを実行して、残りの更新を終えます。

   ```bash
   pacman -Syu
   ```

4. 同じ端末で次を順に実行します。インストールの確認が出たら `Y` を入力して進めます。

   ```bash
   pacman -S mingw-w64-ucrt-x86_64-gcc-fortran
   gfortran --version
   ```

**確認**　`GNU Fortran` とバージョン番号が表示されれば、MSYS2 側の導入は完了です。

公式資料　[MSYS2 の更新](https://www.msys2.org/docs/updating/) ／ [UCRT64 の gfortran パッケージ](https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-gcc-fortran)

## 3　Windows の PATH に gfortran を追加する

PATH は、Windows がコマンドを探すフォルダーの一覧です。ここに UCRT64 の `bin` フォルダーを追加すると、VS Code からも `gfortran` を呼び出せます。

1. Windows のスタートメニューで「環境変数」を検索し、**アカウントの環境変数の編集**を開きます。「システムのプロパティ」が開いた場合は「詳細設定」→「環境変数」を選びます。
2. 上段の**ユーザー環境変数**で `Path` を選び、「編集」→「新規」を押し、`C:\msys64\ucrt64\bin` を1行追加します。すでに同じ行があれば追加は不要です。他の行はそのまま残します。
3. 開いている環境変数のダイアログを「OK」で閉じます。MSYS2 を別の場所に入れた場合は、そのインストール先の `ucrt64\bin` を使います。

![Windows のユーザー環境変数 Path を選び、新規項目に C:\msys64\ucrt64\bin を入れる図](fortran-python-images/02-windows-path.png)

*図2　ユーザーの Path に UCRT64 の bin フォルダーを追加する*

4. 起動中の VS Code と PowerShell を閉じます。スタートメニューから **PowerShell** を新しく開き、次を実行します。

   ```powershell
   where.exe gfortran
   gfortran --version
   ```

**確認**　標準の場所に入れた場合は `C:\msys64\ucrt64\bin\gfortran.exe` と GNU Fortran のバージョンが表示されます。別の gfortran が先に表示される場合は、8章を確認してください。

公式資料　[Microsoft の MinGW 環境構築手順](https://code.visualstudio.com/docs/cpp/config-mingw#_prerequisites)

## 4　VS Code と必要な拡張機能を入れる

### VS Code 本体を入れる

1. [VS Code の公式ダウンロードページ](https://code.visualstudio.com/Download)を開き、Windows の **User Installer（x64）** を選びます。
2. ダウンロードしたインストーラーを実行し、ライセンスとインストール先を確認します。「PATH への追加」が表示された場合は選択したまま進めます。完了後、スタートメニューから「Visual Studio Code」を起動します。

### Modern Fortran と Python を入れる

1. `Ctrl+Shift+X` を押して「拡張機能」（Extensions）を開きます。
2. 検索欄に次の検索文字列を **1つずつ**貼り付け、結果の名前と発行元を確認して「インストール」（Install）を押します。発行元の信頼確認が表示されたら、下記と一致するか確認してから進めます。
   - **Modern Fortran**（Fortran Lang）　`@id:fortran-lang.linter-gfortran`。Fortran の色分けと、保存時の構文診断を行います。
   - **Python**（Microsoft）　`@id:ms-python.python`。インタープリターの選択と、エディターからの実行を行います。

![拡張機能ビューで正確な拡張 ID を検索して Modern Fortran と Python をインストールする図](fortran-python-images/03-vscode-extensions.png)

*図3　拡張機能を ID で絞り込み、発行元を確認してインストールする*

3. 「インストール」が歯車の「管理」ボタンに変われば完了です。再読み込みボタンが出た場合は押します。Python と一緒に追加されることがある Pylance は入力補完、Python Debugger はデバッグ、Python Environments は環境管理を担当します。

公式資料　[VS Code の導入](https://code.visualstudio.com/docs/setup/windows) ／ [拡張機能の操作](https://code.visualstudio.com/docs/configure/extensions/extension-marketplace) ／ [Modern Fortran](https://marketplace.visualstudio.com/items?itemName=fortran-lang.linter-gfortran) ／ [Python](https://marketplace.visualstudio.com/items?itemName=ms-python.python)

## 5　VS Code で Fortran を書いて実行する

1. Windows のエクスプローラーで「ドキュメント」などに `fortran-practice` フォルダーを作ります。VS Code の「ファイル」→「フォルダーを開く」でそのフォルダーを選びます。自分で作ったフォルダーに対して信頼確認が出た場合は、その内容を確認して進めます。
2. VS Code 左側の「エクスプローラー」で新しいファイルを作り、`hello.f90` と入力します。次を貼り付け、`Ctrl+S` で保存します。

   ```fortran
   program hello
     implicit none
     print '(A)', 'Hello, Fortran!'
   end program hello
   ```

3. 「ターミナル」→「新しいターミナル」を押します。ターミナルの右上に表示されるプロファイルが PowerShell であることを確認します。別シェルが開いた場合は、`+` の横のメニューから PowerShell を開きます。
4. ターミナルで1行目を実行します。コンパイルエラーがなければ、2行目を実行します。

   ```powershell
   gfortran -Wall -Wextra hello.f90 -o hello.exe
   .\hello.exe
   ```

![VS Code で hello.f90 を保存し、PowerShell でコンパイルして Hello, Fortran! を表示する図](fortran-python-images/04-fortran-run.png)

*図4　エディターで保存し、ターミナルでコンパイルと実行を行う*

**確認**　`Hello, Fortran!` が表示されます。`-o hello.exe` は生成するファイル名、`-Wall -Wextra` は警告を表示する指定です。ソースを変更したら、保存・再コンパイル・実行の順に進めます。

## 6　Windows に Python 3 をインストールする

### Python が使えるか確認する

スタートメニューから PowerShell を開き、次を実行します。`Python 3.` から始まるバージョンが出て、授業で指定されたバージョンと合っていれば7章へ進みます。

```powershell
python --version
```

### Python install manager を使う

1. [Python の公式ダウンロードページ](https://www.python.org/downloads/)を開き、Windows 用の **Python install manager** をダウンロードします。開いたインストール画面で「インストール」を選びます。
2. PowerShell を閉じて開き直し、次のコマンドを順に実行します。`py install 3` は Python 3 系を導入します。例えば授業で 3.13 系を指定された場合は `py install 3.13` を使います。

   ```powershell
   py install 3
   python --version
   ```

![Python install manager を入れ、新しい PowerShell で py install 3 と python --version を実行する図](fortran-python-images/05-python-runtime.png)

*図5　Python 3 をインストールしてバージョンを確認する*

**確認**　`Python 3.x.y` に相当するバージョン表示が出ます。希望するバージョンと違う場合は、7章の仮想環境を作るコマンドでバージョンを指定します。

**旧ランチャーがある場合**　`py install 3` が `install` というファイルを開けないと表示したら、代わりに `pymanager install 3` を実行します。Microsoft Store が開く場合は9章を参照してください。

公式資料　[Windows で Python を使う](https://docs.python.org/3/using/windows.html)

## 7　VS Code で Python の仮想環境を選んで実行する

### 仮想環境を作って選択する

1. VS Code で `fortran-practice` フォルダーを開き、新しい PowerShell ターミナルで次を実行します。`.venv` にこの練習用の Python 環境が作られます。授業で 3.13 系を指定された場合は、そのバージョンを導入した上で `py -3.13 -m venv .venv` を使います。

   ```powershell
   python -m venv .venv
   ```

2. `Ctrl+Shift+P` でコマンドパレットを開き、`Python: Select Interpreter` を検索します。候補の **.venv** を選びます。候補にない場合は「インタープリターパスを入力」（Enter interpreter path）から、作業フォルダーの `.venv\Scripts\python.exe` を指定します。

![コマンドパレットで Python: Select Interpreter を開き、.venv を選び、Python ファイルを実行する図](fortran-python-images/06-python-interpreter.png)

*図6　作業フォルダーの仮想環境を選んで Python を実行する*

### Python ファイルを作って実行する

3. `hello.py` を作り、次を貼り付けて `Ctrl+S` で保存します。

   ```python
   print("Hello, Python!")
   ```

4. `hello.py` を表示した状態で、右上の ▶ にカーソルを合わせ、「Python ファイルの実行」（Run Python File）を選びます。ターミナルに **Hello, Python!** と出れば完了です。

仮想環境を有効化できない場合は、作業フォルダーの PowerShell で Python を直接指定して実行できます。

```powershell
.\.venv\Scripts\python.exe .\hello.py
```

公式資料　[VS Code の Python 環境](https://code.visualstudio.com/docs/python/environments) ／ [Python の仮想環境](https://docs.python.org/3/library/venv.html)

## 8　完了を確認し Fortran のエラーに対処する

- **コンパイラ**　VS Code の PowerShell で `gfortran --version` を実行すると、バージョンが表示されます。
- **拡張機能**　「拡張機能」で Modern Fortran と Python がインストール済みと確認できます。
- **Fortran**　`hello.f90` をコンパイルして実行すると `Hello, Fortran!` と表示されます。
- **Python**　インタープリターに `.venv` を選択し、`hello.py` を実行すると `Hello, Python!` と表示されます。

Python の実体も確認する場合は、VS Code の新しい PowerShell ターミナルで次を実行します。1行目に作業フォルダーの `.venv\Scripts\python.exe` が表示されれば、ターミナルでも仮想環境が選ばれています。2行目は仮想環境をパスで直接指定してバージョンを確認します。

```powershell
python -c "import sys; print(sys.executable)"
.\.venv\Scripts\python.exe --version
```

### Fortran が動かないとき

- **pacman が見つからない**　入力先を確認します。スタートメニューで「MSYS2 UCRT64」を開き、2章をやり直します。
- **gfortran が見つからない**　`Test-Path 'C:\msys64\ucrt64\bin\gfortran.exe'` を PowerShell で実行します。`False` ならインストール先または2章を確認します。`True` なら3章の PATH を確認し、VS Code を起動し直します。
- **別の gfortran が先に表示される**　`where.exe gfortran` で表示された場所を確認します。練習のコンパイルを続ける場合は、5章の `gfortran` を `& 'C:\msys64\ucrt64\bin\gfortran.exe'` に置き換えて実行できます。既存の PATH に別のコンパイラがある場合は、担当教員に設定を確認してください。
- **hello.f90 や hello.exe が見つからない**　PowerShell の `Get-Location` と `Get-ChildItem` で、現在のフォルダーと保存したファイル名を確認します。コンパイル時にエラーが出ていれば、エラーに示された行を修正し、保存して再コンパイルします。
- **DLL が見つからない**　3章と同じ UCRT64 の `bin` が PATH に入っているか確認し、新しいターミナルで実行し直します。

## 9　Python と拡張機能のトラブルに対処する

### Python の実行と仮想環境

- **python と入力すると Microsoft Store が開く**　Python install manager の導入を確認します。Windows の「設定」→「アプリ」→「アプリの詳細設定」→「アプリ実行エイリアス」で「Python (default)」のエイリアスを確認し、PowerShell を開き直します。[Python 公式の対処手順](https://docs.python.org/3/using/windows.html#troubleshooting)
- **Python: Select Interpreter が見つからない**　Microsoft の Python 拡張機能が現在のウィンドウで有効か確認し、`hello.py` を開いてからコマンドを検索します。
- **.venv が候補に出ない**　PowerShell で `Test-Path .\.venv\Scripts\python.exe` を実行します。`True` なら7章のパス指定を使います。`False` なら `Get-Location` で練習フォルダーにいることを確認し、仮想環境を作ります。
- **Activate.ps1 の実行が拒否される**　7章末尾のとおり、仮想環境にある Python の実行ファイルを直接指定します。この方法では PowerShell の実行ポリシーの変更は不要です。
- **別の Python で実行される**　インタープリターを選び直し、既存のターミナルを閉じて新しく開きます。8章の確認コマンドで使われている Python を調べます。

### Fortran の色分けと診断

- **.f90 の色分けが出ない**　ファイル名が `hello.f90` であることと、Modern Fortran が有効であることを確認します。画面右下が「プレーンテキスト」の場合は、そこを押して `Fortran` を検索し、自由形式（Free Form）を選びます。
- **Modern Fortran が gfortran を見つけられない**　まず3章と同じコマンドで VS Code 内から gfortran が動くかを確認します。診断だけが動かないときは、`Ctrl+,` で設定を開き、`fortran.linter.compilerPath` を検索します。表示された入力欄に `C:\msys64\ucrt64\bin\gfortran.exe`（または実際のパス）を入力し、ソースを保存して確認します。[Modern Fortran の設定](https://marketplace.visualstudio.com/items?itemName=fortran-lang.linter-gfortran)

担当教員に相談するときは、止まった章、入力したコマンド、画面に出たエラー全文を伝えてください。

## 10　補足　Fortran の入力補完とビルド操作

### 入力補完や定義への移動を使う

`fortls` は Modern Fortran が入力補完や定義への移動に使う言語サーバーです。7章を完了してから、練習フォルダーの PowerShell で次を実行します。

```powershell
.\.venv\Scripts\python.exe -m pip install fortls
(Resolve-Path .\.venv\Scripts\fortls.exe).Path
```

表示された絶対パスをコピーします。VS Code で `Ctrl+,` を押して設定を開き、「ワークスペース」側で `fortran.fortls.path` を検索して貼り付けます。設定後は VS Code を開き直して `hello.f90` を開きます。

公式資料　[fortls の導入](https://fortls.fortran-lang.org/quickstart.html) ／ [Modern Fortran と fortls の連携](https://marketplace.visualstudio.com/items?itemName=fortran-lang.linter-gfortran)

### Ctrl+Shift+B でサンプルをコンパイルする

毎回同じコマンドで `hello.f90` をコンパイルする場合は、練習フォルダー内に `.vscode` フォルダーを作り、その中に `tasks.json` を保存します。すでに授業用の設定がある場合は、そのファイルを上書きする前に担当教員の手順を確認してください。

```json
{
  "version": "2.0.0",
  "tasks": [
    {
      "label": "Build Fortran hello",
      "type": "process",
      "command": "gfortran",
      "args": ["-Wall", "-Wextra", "hello.f90", "-o", "hello.exe"],
      "options": { "cwd": "${workspaceFolder}" },
      "group": { "kind": "build", "isDefault": true }
    }
  ]
}
```

`Ctrl+Shift+B` を押すと、このタスクが実行されます。ビルドが終わったら、PowerShell ターミナルで `.\hello.exe` を実行してください。[VS Code タスクの公式資料](https://code.visualstudio.com/docs/debugtest/tasks)
