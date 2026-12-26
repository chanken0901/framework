# ケース設定と拡張YAML

更新日 2026-12-07

## 1. 方針

環境設計書バージョン2では計算種類と使用機能を選び、必要な設定欄を生成する。
通常は数値・入力ファイルを生成後の `case.yaml` に記述する。定型ケースでは設計書の `case.settings` に条件をまとめて指定できる。この場合は生成時に必須欄をすべて埋める。`__REQUIRED__`は必須項目の未設定を表し、
入力生成前に置き換える。詳細は[新しい生成・更新手順](ENVIRONMENT_V2.md)を参照。

| ファイル | 役割 | 編集 |
|---|---|---|
| `case.yaml` | 使用する機能と通常の計算条件 | 利用者 |
| `config/*.yaml` | 明示参照した拡張の詳細 | 利用者 |
| `docs/README.md` | ケース編集の入口・機能別資料への案内 | 参照用 |
| `resolved_case.yaml` | 拡張を合成した設定の記録 | 自動生成 |
| `input.dat` / `input.nml` | ソルバー用入力 | 自動生成 |
| `case_index.csv` | 全ケースの概要一覧 | 自動更新 |
| 比較CSV | 選択したケースと条件の比較 | 必要時に生成 |

新規生成する単成分NSEの`case.yaml`は、選択されていない流れ場、外力、
非hybrid時のhybrid設定と独立した説明コメントを省く。値を持つ通常の計算条件は残す。
編集時は`case.yaml`と同じ階層の`docs/README.md`を入口とする。
全選択肢と説明は`docs/case_template.yaml`に配置する（生成元の
`templates/case_template.yaml`も保持する）。機能を切り替える際は、
`docs/solver/`の設定例とテンプレートから必要なセクションをコピーして設定する。
`flow.type`だけを変更しても、流れ場固有の設定は自動追加されない。
資料は生成時点のコピーであり、`docs/`内のYAMLは計算に読み込まれない。
既存ケースの読込み・再生成や`case.create: false`による取込みでは省略処理を行わない。
未知の流れ場の設定は削除しない。

`resolved_case.yaml`は拡張の合成結果であり、ソルバー内部の全既定値を展開したものではない。
既定値の完全な確定・項目定義からのリファレンス自動生成は今後の段階とする。
台帳の列・比較出力・移行手順は[台帳仕様](CASE_INDEX.md)を参照する。


通常の格子、初期条件、時間積分、数値解法、並列数、出力設定は、従来どおり
`case.yaml`へ記述する。多成分、熱力学、輸送、将来の化学反応など、追加モデルだけを
`config/*.yaml`へ分離する。

旧来の一体型`case.yaml`もそのまま読み込める。既存ケースを移行しなくてもよい。
新しい分割形式を使う場合だけ、`case.yaml`へ`schema_version: 2`と`extensions`を記述する。

## 2. 生成される構成

Stage 4の多成分・粘性ケースは次の構成になる。

```text
cases/case0001/
├── case.yaml
├── docs/
│   ├── README.md                 編集ガイド
│   ├── case_template.yaml        詳細な参照テンプレート
│   ├── CASE_CONFIGURATION.md     共通仕様
│   └── solver/                   モデル別の設定例・制約
├── config/
│   ├── multicomponent.yaml
│   ├── thermodynamics.yaml
│   └── transport.yaml
├── resolved_case.yaml
├── input.dat
└── notes.md
```

`case.yaml`は利用する拡張だけを明示的に参照する。

```yaml
schema_version: 2

physics:
  model: nse_multicomponent

extensions:
  multicomponent: config/multicomponent.yaml
  thermodynamics: config/thermodynamics.yaml
  transport: config/transport.yaml

grid:
  nx: 64
  ny: 4
  nz: 4
```

拡張ファイルは、種類と設定本体を次の形式で宣言する。

```yaml
schema_version: 1
extension: transport
config:
  model: mixture_averaged
  reference_dynamic_viscosity: 1.8e-5
  prandtl_number: 0.72
```

現在登録されている拡張と、合成後の配置先は次のとおり。

| `extensions`のキー | 合成後の配置先 |
|---|---|
| `multicomponent` | `physics.multicomponent` |
| `thermodynamics` | `thermodynamics` |
| `transport` | `transport` |
| `chemistry` | `chemistry` |
| `geometry` | `geometry` |
| `fluctuating_hydrodynamics` | `physics.fluctuating_hydrodynamics` |

ファイルは自動検索しない。`case.yaml`の`extensions`に書かれたファイルだけを読む。
このため、別の計算用設定が同じディレクトリにあっても誤って混入しない。

## 3. 機能別の設定例

[時間発展型平面噴流](../../../SolverLibrary/NSE/docs/physics/NSE_TEMPORAL_PLANAR_JET.md)では
`physics.nse.mach_number`、`flow.temporal_planar_jet`、`grid`、`time` を両ケースで揃える。
`config/fluctuating_hydrodynamics.yaml` の `config.reference: temporal_planar_jet` は基準量を自動算定する。
熱ゆらぎの有無は `config.enabled: true` のまま `config.noise_enabled` で切り替える。

その他の計算で熱ゆらぎを使う場合だけ、`config/fluctuating_hydrodynamics.yaml` の `config.reference` に設定された基準密度、基準長さ、比気体定数の既定値を確認する。[ゆらぎの設定例と単位](../../../SolverLibrary/NSE/docs/physics/NSE_FLUCTUATING_HYDRODYNAMICS.md#設定)を参照する。

多成分・輸送・反応・面別境界の詳細例とStage対応表は
[拡張設定のサンプル](CASE_CONFIGURATION_EXAMPLES.md)へ分離した。
完全なひな型は[case_templates/](../case_templates/)を参照する。

### 平面噴流の無反射境界

[平面噴流の設計書](../environment.temporal_planar_jet.yaml)では Delgado-Buscalioni と Dejoan（2008）の音響無反射境界を使う。
この方式には粘性を含む単成分NSE（`nv: 5`、正の Reynolds 数、`viscous_scheme: central6` または `fv2`）を使い、x と z を周期、y 両端を無反射にする。
噴流では両面とも静止周囲流を参照する。生成済みケースの境界を変更するには、`case.yaml` の `boundary` を次のように置き換える。

```yaml
boundary:
  faces:
    x_min: {type: periodic}
    x_max: {type: periodic}
    y_min: {type: non_reflecting, reference_state: ambient}
    y_max: {type: non_reflecting, reference_state: ambient}
    z_min: {type: periodic}
    z_max: {type: periodic}
  reference_states:
    ambient: {source: temporal_planar_jet.ambient}
  non_reflecting:
    formulation: delgado_dejoan_2008
    delta_r: 0.4
```

`delta_r` には正の有限値を指定する。省略時は 0.4。境界単独で比較できるように、
`flow.temporal_planar_jet` の `sponge_width` と `sponge_strength` をともに 0 にする。

揺らぎ拡張を有効にする場合は `viscous_scheme: central6` とし、
`config/fluctuating_hydrodynamics.yaml` の `config` 内で次の設定を使う。
`noise_enabled: false` の比較ケースでも両面の設定を保つ。

```yaml
  boundary_models:
    y_min: thermal_reservoir
    y_max: thermal_reservoir
```

熱雑音を有効にしたときは輸送熱浴の確率応力と確率熱流束を使う。境界専用の乱数は追加しない。
この実装は3次元セル中心配置なので、熱平衡での分散は別途検証が必要。

従来方式に戻す場合は `boundary.non_reflecting` の中を
`formulation: characteristic_relaxation`、`relaxation_strength: 0.1`、`length_scale: auto` に置き換え、`delta_r` を削除する。
既存の `case.yaml` で `formulation` を省略している場合も従来方式になる。
従来の噴流例と同じ条件にするには、スポンジ幅を 8、強さを 0.2 に戻し、揺らぎ拡張を使う場合は y 両端を `no_external_noise` にする。
変更後は次節の手順で入力を再生成する。

## 4. 編集と入力再生成

既存の単成分NSEケースでKEEP6とWENO5-Z/Roeを組み合わせるには、`case.yaml` の既存の `numerics` 内を次のように更新する。流れ場の初期スペクトルは独立に選べる。

```yaml
numerics:
  convective_scheme: hybrid
  hybrid:
    smooth_scheme: keep6
    shock_scheme: weno5z_roe
    sensor: ducros_pressure
    sensor_onset: 0.01
    sensor_full: 0.10
```

`hybrid` では圧力センサーと密度差センサーを常に併用し、大きい方の混合率を使う。`sensor_onset` と `sensor_full` は圧力側だけに適用する。密度差側は対象面と前後2面ずつの `|ρR−ρL|/(ρR+ρL)` の最大値で判定し、閾値は0.04と0.15で固定する。追加の設定は不要。格子・物性・時間条件の必須欄を埋めた後、生成環境のルートで `python tools/run_case.py --prepare` を実行する。ケース内の `input.dat` で `convective_scheme` と `hybrid_sensor_onset`、`hybrid_sensor_full` の反映を確認できる。[ハイブリッド流束の仕様](../../../SolverLibrary/NSE/docs/numerics/NSE_HYBRID_FLUX.md)

利用者が編集するのは`case.yaml`と、そこから参照される`config/*.yaml`である。
まず同じディレクトリの`docs/README.md`を開き、流れ場に対応する設定例を確認する。
下記コマンドは実行環境ルート（`environment.lock.json`のある場所）で実行する。
`resolved_case.yaml`と`input.dat`は生成物なので直接編集しない。

Windows（PowerShell）:

```powershell
python .\tools\run_case.py --prepare
```

Linux（bash）:

```bash
python3 ./tools/run_case.py --prepare
```

`run_case.py`は`case.yaml`だけでなく、参照中の拡張YAMLの更新時刻も確認する。
いずれかが`input.dat`より新しければ、自動的に設定を再合成して入力を再生成する。

`case_input.py`を直接使った場合も、入力生成に成功すると同じケースディレクトリへ
`resolved_case.yaml`を出力する。このファイルは全拡張を展開した単独で読める設定で、
実行条件の確認と再現性記録に使用できる。

`created_at`などの日時・日付は、`resolved_case.yaml`ではISO形式の文字列として
保存する。YAML読込み時に日時型へ変換される環境でも生成でき、タイムゾーンと
小数秒を保持する。元の`case.yaml`や拡張YAMLを変更する必要はない。

## 5. エラーにする条件

曖昧な設定や可搬性を損なう参照は、暗黙の優先順位を付けず入力生成前に拒否する。

- 同じ項目を`case.yaml`本体と拡張YAMLの両方に定義した
- 未登録の拡張名を指定した
- `case.yaml`の`extensions`と拡張ファイル内の`extension`が一致しない
- 拡張ファイルの`schema_version`が1ではない
- 絶対パス、`..`、シンボリックリンク、junctionを参照した
- 同じ拡張ファイルを複数の拡張名から参照した
- 拡張ファイルに`schema_version`、`extension`、`config`以外の最上位キーがある

拡張パスは常に`case.yaml`が置かれたディレクトリを基準に解決する。したがって、
Windowsで生成したケースをLinuxへ移しても、相対ディレクトリ構成を保てば変更は不要である。

## 6. 旧形式との互換性

次のような従来の単一ファイル形式は引き続き有効である。

```yaml
physics:
  model: nse_multicomponent
  multicomponent:
    mode: inviscid_euler
    species: [species_a, species_b]

thermodynamics:
  model: calorically_perfect
  gamma: 1.4
```

旧形式には`extensions`を書かない。分割形式と旧形式の定義を混在させると重複エラーに
なるため、移行するときは対象セクション全体を拡張ファイルへ移す。

## 7. 開発者が拡張種類を追加する場合

新しい種類を追加するときは、次の順で明示的に登録する。

1. `case_configuration.py`の`EXTENSION_TARGETS`へ名前と合成先を追加する。
2. `case_templates/extensions/`へ拡張テンプレートを追加する。
3. 必要な計算だけ、`environment_options.yaml`の`extension_templates`へ登録する。
4. `environment.schema.json`の拡張名一覧を更新する。
5. 合成先、重複拒否、ケース外参照拒否、入力再生成を自動テストへ追加する。

この登録手順により、新機能を追加しても既存の単成分NSEや不要な計算設定へ項目を
増やさずに済む。
