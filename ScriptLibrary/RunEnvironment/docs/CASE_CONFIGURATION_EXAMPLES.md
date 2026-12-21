# 拡張設定の機能別サンプル

[共通仕様に戻る](CASE_CONFIGURATION.md)

多成分・熱力学・輸送・反応・面別境界の設定例です。
完全な実行用テンプレートは [case_templates/](../case_templates/) を参照してください。

## 機能と生成ファイル（Stage対応表）

| 計算 | 生成する拡張YAML |
|---|---|
| Stage 0 基盤 | `multicomponent.yaml` |
| Stage 1 パッシブスカラー | `multicomponent.yaml` |
| Stage 2 非粘性多成分 | `multicomponent.yaml`, `thermodynamics.yaml` |
| Stage 3 温度依存熱力学 | `multicomponent.yaml`, `thermodynamics.yaml` |
| Stage 4 粘性・拡散・熱伝導 | `multicomponent.yaml`, `thermodynamics.yaml`, `transport.yaml` |
| Stage 5 0次元有限反応速度化学 | `multicomponent.yaml`, `thermodynamics.yaml`, `chemistry.yaml` |
| Stage 6 反応性多成分流 | `multicomponent.yaml`, `thermodynamics.yaml`, `transport.yaml`, `chemistry.yaml` |
| Stage 7 反応衝撃波管・面別境界 | `multicomponent.yaml`, `thermodynamics.yaml`, `transport.yaml`, `chemistry.yaml` |

非反応計算では`chemistry.model`の既定値が`none`なので、空の化学反応設定ファイルは
生成しない。Stage 5からStage 7が`config/chemistry.yaml`を生成する。Stage 5は格子輸送を
行わないため`transport.yaml`を生成せず、Stage 6とStage 7は流体輸送と反応を結合するため両方を生成する。

Stage 5の反応式はspecies名をキーにして記述する。`orders`を省略すると反応物の
量論係数を反応次数として使う。入力生成時にspecies名、係数の正値性、分子量を
含む反応式の質量保存を検査する。

```yaml
schema_version: 1
extension: chemistry
config:
  model: one_step_arrhenius
  reaction:
    reactants: {fuel: 1.0, oxidizer: 1.0}
    products: {product: 2.0}
    pre_exponential_factor: 1000.0
    temperature_exponent: 0.0
    activation_temperature: 2000.0
```

0次元反応器の初期状態、時間刻み、出力条件は通常の実行条件なので`case.yaml`に
残す。質量分率もspecies名で指定する。

```yaml
flow:
  type: homogeneous_reactor
  homogeneous_reactor:
    density: 1.0
    temperature: 1200.0
    mass_fractions: {fuel: 0.5, oxidizer: 0.5, product: 0.0}

time:
  dt: 0.0
  maximum_dt: 1.0e-3
  chemistry_cfl: 0.1
  nsteps: 100
```

Stage 6では流体と化学の刻み制約、結合方式を`case.yaml`へ記述する。
`dt: 0.0`では対流・拡散・化学制約の最小値を使い、固定`dt`では化学半stepだけを
`maximum_chemistry_substeps`の範囲内で自動subcycleする。

```yaml
time:
  cfl: 0.2
  diffusion_cfl: 0.4
  chemistry_cfl: 0.1
  maximum_chemistry_substeps: 10000
  dt: 0.0
  nsteps: 20

numerics:
  convective_scheme: rusanov1
  boundary_condition: periodic
  time_integration: ssprk3
  coupling_scheme: strang
  chemistry_time_integration: ssprk3_subcycled
```

Stage 7では6物理面を`boundary.faces`で個別に指定する。`dirichlet`と
`non_reflecting`は、密度、3方向速度、圧力、全species質量分率を持つ
`reference_state`を参照する。周期境界は同じ方向の両面を対で指定する。

```yaml
flow:
  type: reactive_shock_tube
  reactive_shock_tube:
    initial_condition: reactive_shock_tube_x
    interface_location: 0.35
    left:
      density: 1.0
      velocity: [0.0, 0.0, 0.0]
      pressure: 356334.11220656743
      mass_fractions: {fuel: 0.45, oxidizer: 0.45, product: 0.10}
    right:
      density: 1.0
      velocity: [0.0, 0.0, 0.0]
      pressure: 267250.5841549256
      mass_fractions: {fuel: 0.49, oxidizer: 0.49, product: 0.02}

boundary:
  faces:
    x_min: {type: dirichlet, reference_state: driver}
    x_max: {type: non_reflecting, reference_state: far_field}
    y_min: {type: periodic}
    y_max: {type: periodic}
    z_min: {type: periodic}
    z_max: {type: periodic}
  reference_states:
    driver:
      density: 1.0
      velocity: [0.0, 0.0, 0.0]
      pressure: 356334.11220656743
      mass_fractions: {fuel: 0.45, oxidizer: 0.45, product: 0.10}
    far_field:
      density: 1.0
      velocity: [0.0, 0.0, 0.0]
      pressure: 267250.5841549256
      mass_fractions: {fuel: 0.49, oxidizer: 0.49, product: 0.02}
  non_reflecting:
    formulation: characteristic_relaxation
    relaxation_strength: 0.1
    length_scale: auto

output:
  write_final: true
  filename: multicomponent_reactive_shock_tube_final.csv
  write_snapshots: true
  write_history: true
  output_every: 5
  snapshot_prefix: multicomponent_reactive_shock_tube
  history_filename: multicomponent_reactive_shock_tube_history.csv
```

完全なひな型は`case_templates/nse_multicomponent_reactive_shock_tube.yaml`にある。
Stage 6 profileへStage 7専用の初期条件または面別境界を指定した場合は、対応profileへの
変更を促すエラーにする。

