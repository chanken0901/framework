# ResearchRuns統合・リンク作成ツール

> このツールの既存リンク移行機能はWindows向けです。Linuxでの標準配置とbashコマンドは[`../../docs/WINDOWS_LINUX_COMMANDS.md`](../../docs/WINDOWS_LINUX_COMMANDS.md)を参照してください。Linuxでは通常、`$HOME/ResearchRuns`と各自のクローン先を直接使用し、Windows互換ジャンクションは作成しません。

`<旧設計書フォルダ>`に置いていた設計書を実行環境のルートへ統合し、
実行環境からローカルFrameWorkを参照できるようにします。

実行後の標準構成は次のとおりです。

```text
${USERPROFILE}\ResearchRuns\
  ├─ Designs\       # 設計書の実体
  ├─ FrameWork\     -> <FrameWorkのクローン先>
  ├─ gpe_case0001\
  ├─ gpe_case0002\
  └─ ...

<旧設計書フォルダ>\ -> ${USERPROFILE}\ResearchRuns\Designs
```

`<旧設計書フォルダ>`は互換リンクとして残るため、以前のコマンドもそのまま
使用できます。FrameWork側にはResearchRunsへの逆リンクを作らないため、
再帰的なフォルダ走査は発生しません。

## 安全性

- `<旧設計書フォルダ>`だけが存在する場合は、フォルダごと`Designs`へ移動します。
- 両方に内容がある場合は、同名項目がなければ統合します。
- 同名項目がある場合は、上書きせずエラーで停止します。
- 通常のフォルダがリンク予定位置を占有している場合も停止します。
- `--remove`はリンクだけを解除し、設計書、ソース、計算結果を削除しません。

## 設定

付属の`workspace_links.yaml`をコピーして、利用するPC向けの設定を保存します。
以下の例では、旧設計書フォルダの絶対パスを環境変数`LEGACY_DESIGNS`に、クローン先を`FRAMEWORK_ROOT`に渡します。

```yaml
schema_version: 1
execution_root: ${USERPROFILE}/ResearchRuns
link_type: auto

design_environment:
  legacy_path: ${LEGACY_DESIGNS}
  integrated_path: ${USERPROFILE}/ResearchRuns/Designs
  keep_legacy_link: true

links:
  framework:
    name: FrameWork
    target: ${FRAMEWORK_ROOT}
```

`link_type: auto`はWindowsでディレクトリ・ジャンクションを使用します。
Windowsのローカルフォルダでは通常、管理者権限は不要です。

## 操作

FrameWorkのクローン先のルートでPowerShellを開きます。
次の`$config`は、上記の内容を保存した設定ファイルの絶対パスです。

```powershell
$env:FRAMEWORK_ROOT = (Get-Location).Path
$env:LEGACY_DESIGNS = Read-Host "旧設計書フォルダの絶対パス"
$tool = "$env:FRAMEWORK_ROOT\ScriptLibrary\WorkspaceLinks"
$config = Read-Host "workspace_links.yaml のコピーの絶対パス"
```

まず現在の状態を確認します。

```powershell
python "$tool\setup_workspace_links.py" "$config" --status
```

移動・作成予定を確認します。この段階では変更しません。

```powershell
python "$tool\setup_workspace_links.py" "$config" --apply --dry-run
```

表示内容に問題がなければ、設計環境の統合とリンク作成を実行します。

```powershell
python "$tool\setup_workspace_links.py" "$config" --apply
```

統合後は次のパスを使用できます。

```powershell
Set-Location "$env:USERPROFILE\ResearchRuns"
Set-Location "$env:USERPROFILE\ResearchRuns\Designs"
Set-Location "$env:USERPROFILE\ResearchRuns\FrameWork"
```

接続先を設計書で変更した場合は、リンクだけを安全に張り替えます。

```powershell
python "$tool\setup_workspace_links.py" "$config" --apply --replace-links --dry-run
python "$tool\setup_workspace_links.py" "$config" --apply --replace-links
```

リンクを解除する場合は次を使います。`ResearchRuns\Designs`の実体は残ります。

```powershell
python "$tool\setup_workspace_links.py" "$config" --remove --dry-run
python "$tool\setup_workspace_links.py" "$config" --remove
```

## Linux（bash）の標準配置

`setup_workspace_links.py`の旧`<旧設計書フォルダ>`移行処理はWindows専用なので、
Linuxでは実行しません。次のように実体ディレクトリを作成し、必要な場合だけ
FrameWorkへのシンボリックリンクを追加します。

```bash
mkdir -p "$HOME/ResearchRuns/Designs"
# FrameWorkのクローン先のルートで実行
framework="$(pwd -P)"
if [ ! -e "$HOME/ResearchRuns/FrameWork" ]; then
  ln -s "$framework" "$HOME/ResearchRuns/FrameWork"
fi

ls -ld "$HOME/ResearchRuns/Designs" "$HOME/ResearchRuns/FrameWork"
readlink -f "$HOME/ResearchRuns/FrameWork"
```

リンクだけを解除する場合は、対象がシンボリックリンクであることを確認してから
次を実行します。リンク先のFrameWork本体は削除されません。

```bash
test -L "$HOME/ResearchRuns/FrameWork" && rm "$HOME/ResearchRuns/FrameWork"
```
