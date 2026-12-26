# 単成分NSE：Landau–Lifshitz揺らぎ拡張

## 熱ゆらぎだけを切り替える比較

両ケースで `config.enabled: true` を維持する。`config.noise_enabled: false` は
粘性・熱伝導の離散化と境界閉包を保って確率流束だけを止める。`true`（省略時）で物理振幅を使う。
`enabled: false` にすると通常のNSEの粘性演算子に戻る。
[平面噴流の実行例](NSE_TEMPORAL_PLANAR_JET.md)では温度・圧力・マッハ数・レイノルズ数から基準量を求める。

## 対応範囲

単成分理想気体・一定比熱比・体積粘性ゼロのLLNS拡張。粘性・熱伝導には温度依存のSutherland則または一定係数を使う。
反応や化学種は不要。無効時は従来NSEの演算経路を維持する。

- 対応：直交一様格子・方向分離sinh・atanh不等間隔格子、周期／無反射境界、CPU MPI/OpenMP、CUDA／MPI+CUDA、固定／CFL可変時間刻み。
- 初期値の平衡試験には、共通環境設計で `scenario: uniform_rest` を選ぶ。生成されたケースの `flow.uniform_state` には無次元密度 `1.0` と無次元圧力 `0.714286` が入る。圧力は `gamma = 1.4` のときの `1/gamma` を丸めた固定の初期値であり、`gamma` を変更しても自動更新されない。速度は全セル・全方向で厳密にゼロとなる。
- 未対応：鏡像／固定値境界との揺らぎ、一般座標、多成分・反応流への揺らぎ追加。
- 無反射面の熱浴は粘性・熱伝導を介して外部と結合する。y両端の `delgado_dejoan_2008` では
  同じ確率流束が入射音波を励起する。音響モードの平衡分散は別途検証する。
- 有効時は粘性・熱伝導を専用の前進勾配／随伴発散演算子に置換する。
  **通常の六次精度粘性演算子へ単に乱数を加える仕様ではない**。
  交差微分を含む輸送全体は空間一次精度（軸方向単独の拡散は二次精度）。
- 対流はKEEP2、KEEP6、WENO5Z＋Roe、HYBRIDを選択可能。
  WENO/HYBRIDの人工的な数値散逸に対応する熱雑音は追加しない。
  したがって物理的輸送と雑音の整合性とは別に、数値散逸による揺らぎの減衰があり得る。
  特に平衡統計を調べる場合はKEEP6を推奨し、格子・時間刻み依存性を確認する。
- 決定論的SSPRK3の後に、ステップ開始状態で評価したItô増分を一回加える。
  確率系としては弱一次精度。有限dtで平衡分散が厳密になる方式ではない。
- 検証は一様・静止平衡で線形化した散逸／雑音の整合性が中心。
  非線形・強非平衡の不変分布や全波数の動的構造因子は未検証。
  初版は研究・検証用途とし、実ケースでは格子／dt収束と統計の確認が必要。

## Landau–Lifshitzの項

密度に直接雑音を加えず、運動量と全エネルギーへ追加する。

```text
momentum: div(Sigma)
energy:   div(Sigma . u + Xi)

<Sigma_ij(x,t) Sigma_kl(x',t')>
 = 2 k_B mu T (delta_ik delta_jl + delta_il delta_jk
              - (2/3) delta_ij delta_kl) delta(x-x') delta(t-t')
<Xi_i(x,t) Xi_j(x',t')>
 = 2 k_B kappa T^2 delta_ij delta(x-x') delta(t-t')
<Sigma_ij Xi_k> = 0
```

いずれも零平均のガウス雑音。応力は対称・トレースゼロ、熱流束とは独立である。
これは乱流forcingとは別の熱揺らぎである。
参考：[Donevほか、LLNSの離散化と揺動散逸関係](https://arxiv.org/html/0906.2425v2)。
同論文の高次RK方式をそのまま実装したものではない。

## 無次元化

標準の`viscosity_model: sutherland`では、流束の評価点の局所温度から粘性係数を計算し、一定Prandtl数から熱伝導係数を求める。
決定論的な粘性・熱伝導と確率的な応力・熱流束は同じ輸送係数モデルを使う。
配布するv1の揺らぎデモは`constant`を指定する。

本ソルバーで`theta = p/rho = R_specific*T_physical/U_ref^2`とすると、

```text
beta = k_B / (rho_ref * R_specific * L_ref^3)
r = theta / theta_ref
mu_star(theta) = (1 / Re) * r^(3/2) * (1+s)/(r+s)   [sutherland]
mu_star(theta) = 1 / Re                            [constant]
kappa_star(theta) = mu_star(theta) * gamma / ((gamma-1) * Pr)
```

`theta_ref`は`viscosity_temperature_ref`、`s`は`sutherland_ratio`です。設定値の詳細は[粘性係数・熱伝導係数の設定](NSE_TRANSPORT.md)を参照してください。

入力生成時に上式の `beta` を計算し、`input.dat` の `fh_boltzmann_number` としてCPU・CUDA共通で渡す。
`k_B = 1.380649e-23 J/K` は内部定数。基準物理量はゆらぎ専用の設定書で指定する。
`theta = p/rho` の無次元化では基準温度が換算式から消える。局所温度と粘性・熱伝導係数は各ステップで評価する。
理想気体のセル内分子数の目安は`N_cell = rho_star * V_star / beta`。
十分多数の分子を含むセルと局所平衡を前提とし、極端な格子細分化では連続体近似が破綻する。

離散化ではデルタ関数を`1/(V_star*dt_star)`で置き換える。
応力の基本振幅は`sqrt(2*beta*mu_star*theta/(V_star*dt_star))`、
熱流束は`sqrt(2*beta*kappa_star*theta^2/(V_star*dt_star))`。
RHSの標準偏差は`dt^(-1/2)`、保存量増分は`dt^(1/2)`となる。

## 離散化・並列再現性

勾配を`D+`、発散を`D- = -(D+)^T`とし、同じ位置に対称応力を構成する。
静止平衡で線形化した運動量の散逸演算子Lと任意の速度プローブwに対し、
`Var(w^T noise_rhs) = -2*beta*theta/(V*dt) * w^T L w`となる。
熱伝導にも同じ随伴対を使う。既存CENTRAL6と異なるので有効時だけ決定論的輸送も置換する。
エネルギー流束は各方向の隣接速度平均と同じ応力を使用する。
周期領域では流束差が相殺され、全質量・全運動量・全エネルギーを丸め誤差範囲で保存する。

乱数はPhilox4x32-10＋Box–Muller。周期折返しした全体セル座標、ステップ、seed、
成分番号で決める。rank／thread番号には依存しない。
[Random123既知解](https://github.com/DEShawResearch/random123/blob/main/tests/kat_vectors)と照合する。
数学ライブラリが異なる機種間の浮動小数点ビット一致は保証しない。
厳密な再開には元の全体ステップも必要。初期場としてSLFを読み直す処理は確率過程の再開ではない。

dtの安定性を各ステップで確認する。負密度／負圧等は元状態へ戻して異常終了する。
受理・棄却による統計の偏りを避けるため、乱数の再抽選や雑音のクリップは行わない。
`time.use_fixed_dt: false`では、ステップ開始状態から移流・拡散と無反射境界の緩和制約でdtを決定し、
MPI全rankで最小値を共有した後、そのdtで新しい雑音を生成する。
雑音振幅は毎回のdtで評価する。更新失敗後のdt半減・再試行は可変刻みでも禁止する。
Brownian bridgeを用いた棄却型の確率適応積分は未実装。
可変刻みで時間平均を評価する場合は、単純なステップ平均ではなく経過時間で重み付けする。
可変刻みの長時間平衡統計の精度は別途収束検証が必要。

### CUDAとMPI＋CUDA

保存変数、応力・熱流束、ステップ開始時に評価する確率増分はGPU上で生成・保持する。
各RKステージでこれらの全配列をCPUへ戻さない。拡張有効時のみ、ghostを含む局所セル数Nに
対して流束12N要素と確率増分5N要素（float64、追加136N byte）を確保する。
既存の保存変数・RK作業配列等のメモリは別途必要。

MPI版は既存のy-z分割と保存変数のhalo交換を使用する。乱数は全体座標から再生成し、
応力や熱雑音をMPI通信しない。halo交換はCPUバッファ経由、または
[CUDA-aware MPI直接通信](../parallel/NSE_CUDA_AWARE_MPI.md)を選択できる。実際のGPUDirect利用は実行環境に依存する。
安定性・異常判定のスカラー通信と出力用転送も残る。dtがいずれかのrankで
安定性制約を超えた場合、または更新後に負密度・負圧等が生じた場合は異常終了する。
通常運用は1 MPI rank／GPUとする。

## 設定

### 既存NSE機能との関係（2026-09-11）

揺らぎは独立したソルバーではなく、`model: nse`の任意拡張として扱う。
新規生成では通常NSEの`case_templates/nse.yaml`を共通元にし、
`nse_fluctuating.yaml`は拡張参照とデモ既定値だけを変更する差分定義になった。
HIT、保存乱流、forcing、境界、hybrid、出力等の設定欄と説明は共通元から
`templates/case_template.yaml`へ継承する。新規の`case.yaml`には使用する機能の設定だけを残す。
機能を切り替える際は、この参照テンプレートから必要なセクションをコピーする。
欄が存在することと、揺らぎ有効時にその組合せが対応済みであることは区別する。
当初は全周期境界が制約だったが、2026-10-15に無反射面を追加した。
KEEP6・固定dtはデモ既定値であり必須条件ではない。

差分定義は`prepare_environment.py`で通常の自己完結型`templates/case_template.yaml`へ展開する。
元の差分ファイルをSetupCaseへ直接渡さない。生成後のcase編集に継承処理は介在せず、
既存case.yamlの条件を自動変更することもない。元テンプレート更新の適用には再生成が必要。

選択したHITとPetersen–Livescu forcingの入力はLLNSの有効／無効で保持する。
CPUでは`cpu_mpi_2decomp_fftw`、単一GPUでは`cuda_single`、MPI＋CUDAでは
`cuda_mpi_cufftmp`が必要で、自動profile選択に従う。forcingは既定`none`のまま。
HIT＋forcing＋LLNSの長時間統計検証済みという意味ではない。

別ソルバーの設定を誤って追加した場合も黙って無視しない。
単成分NSEへchemistry/thermodynamics/transport/geometry、またはphysics.multicomponentを
追加した場合は拒否する。反応・多成分側へ単成分専用のforcingや未対応time/output制御を
追加した場合も拒否する。これらの機能を反応流へ移植した変更ではない。

共通設計書の `models.nse.simulation.fluctuating_hydrodynamics` を `true` にすると、次の参照と設定ファイルが生成される。
通常のNSEでは基準物理量の入力は不要。旧版のデモ設計書では例示用のSI値でTaylor–Green渦を生成する。
既存ケースでも同様に追加できる。

case.yaml（既存のschema_versionは2へ変更）：

```yaml
schema_version: 2
extensions:
  fluctuating_hydrodynamics: config/fluctuating_hydrodynamics.yaml
```

`config/fluctuating_hydrodynamics.yaml` の既定値を示す。数値は対象気体と無次元化に合わせる。

```yaml
schema_version: 1
extension: fluctuating_hydrodynamics
config:
  enabled: true
  model: landau_lifshitz
  reference:
    density: 1.225         # kg/m^3
    length: 1.0e-5         # m
    gas_constant: 287.05   # J/(kg K)
    # temperature: 300.0   # K（任意、記録用）
  seed: 13579
```

有効時は `reference.density`、`length`、`gas_constant` を正の有限値で指定する。
`length` は無次元長さ1の物理長で、実領域の長さを無次元領域長で割った値。格子数や時間刻みは換算に使わない。
既定値では `beta ≈ 3.92636e-11` となる。`reference.temperature` のコメントを外すと正の有限値かを検証し、`resolved_case.yaml` に保存する。`input.dat`、粘性モデルの `viscosity_temperature_ref`、初期温度は変わらない。
旧YAMLの `boltzmann_number` は廃止した。旧行を削除し、`reference` を記入して入力を再生成する。

case.yamlにはCENTRAL6、SSPRK3、正のReとPr、周期または下記の無反射境界を指定する。
対流は`numerics.convective_scheme`で`keep2`、`keep6`、`weno5z_roe`、`hybrid`から選択する。
固定刻みでは`time.use_fixed_dt: true`と正の`time.dt`を指定する。
可変刻みでは`time.use_fixed_dt: false`と`time.cfl`を指定する。
無効化または拡張参照の省略で従来NSEへ戻る。
`enabled: false` では基準量を省略でき、通常の粘性演算子を使う。

## 不等間隔格子（2026-10-13）

上記の拡張参照・設定を維持し、case.yamlの既存grid節に次を追加する。
初期条件は`uniform_flow`、`taylor_green`、または y 方向に atanh を使う `temporal_planar_jet`。境界は周期または下記の無反射にし、
`viscous_scheme: central6`を指定する（実際の輸送は専用随伴対に置換）。

```yaml
grid:
  mapping:
    type: sinh
    strength: [0.4, 1.0, 1.5]
```

既存grid節の格子数・領域長は残す。KEEP2、KEEP6、WENO5Z＋Roe、
KEEP2/KEEP6のHYBRID、固定／CFL可変刻みを使用可能。
不等間隔HIT・乱流取り込み・forcingは対象外。
無反射境界と輸送熱浴は下記のとおり追加したが、噴流入口分布の追加やTNTI実用条件の検証完了ではない。

各方向の重みをh_d、対角積分重みをW=h_x*h_y*h_zとする。
KEEP6およびKEEP6をsmooth側に指定したHYBRIDではh_d=D6(x_d)、
その他は物理セル幅を用いる。したがってKEEP6のWは物理セル体積そのものではない。
周期境界で次の重み付き随伴対を使用する。

```text
G_d f_i = (f_(i+1) - f_i) / h_d(i)
D_d F_i = (F_i - F_(i-1)) / h_d(i)
D = -W^(-1) G^T W
stress amplitude = sqrt(2 beta mu theta / (W dt))
heat amplitude   = sqrt(2 beta kappa theta^2 / (W dt))
```

輸送・雑音の両方を同じ重みで離散化し、周期領域のsum(W Q)を保存する。
上の一様格子でのFDT式は、非一様格子では重み付き内積に読み替える。
KEEP6対流を使っても揺らぎ輸送が六次精度になるわけではない。
GPUでは常駐している格子幅・metricを参照し、この拡張による全配列のCPU往復は追加しない。

SLF再スタートでは全体stepを引き継ぎ、seed・基準物理量・輸送／対流・格子・時間刻み設定を
元計算と一致させる。SLFを指定するだけで拡張設定が自動継承されるわけではない。
無反射面では `boundary_models`、`reference_state`、`boundary.non_reflecting` の方式と係数も同じ設定を維持する。
CPU出力からCPU/CUDA/MPI/MPI＋CUDAへの継続を短時間試験で確認した。
長時間平衡分布、強い格子伸長、非線形非平衡統計は別途収束試験が必要。

## 無反射面と外部の揺らぎ

特性緩和型 `characteristic_relaxation` では無反射面ごとに輸送と雑音の処理を選ぶ。
周期は同一方向の両端をペアにする。無反射の両端で異なるモデルを使うことも可能。
`delgado_dejoan_2008` ではx,zを周期、y両端を無反射とし、両面とも `thermal_reservoir` を指定する。

| boundary_modelsの値 | 粘性・熱伝導と雑音の境界処理 |
|---|---|
| `no_external_noise`（省略時） | 境界を横切る決定論的な粘性応力・熱流束と、それに対応するランダム流束をともにゼロにする。領域内部の熱雑音は残る。対流による流出入は止めない |
| `thermal_reservoir` | reference_stateを固定した外部状態として粘性・熱伝導で結合し、同じ輸送演算に対応するランダム応力・熱流束を加える |

両者で粘性・熱伝導の境界条件自体も異なる。単に境界の乱数だけをON/OFFする比較ではない。
境界モデルを比較する際は、基準物理量や格子などの条件をそろえる。
外部静止流体はreference_stateの`velocity: [0,0,0]`で設定する。
熱浴温度は無次元の`theta_ref = pressure / density`から得る。
以下の圧力・密度は例であり、実際の計算の無次元基準と背景状態に合わせて変更する。

case.yamlの既存boundary節を置き換える例（全6面無反射）：

```yaml
boundary:
  reference_states:
    ambient:
      density: 1.0
      velocity: [0.0, 0.0, 0.0]
      pressure: 0.7142857142857143
  faces:
    x_min: {type: non_reflecting, reference_state: ambient}
    x_max: {type: non_reflecting, reference_state: ambient}
    y_min: {type: non_reflecting, reference_state: ambient}
    y_max: {type: non_reflecting, reference_state: ambient}
    z_min: {type: non_reflecting, reference_state: ambient}
    z_max: {type: non_reflecting, reference_state: ambient}
  non_reflecting:
    formulation: characteristic_relaxation
    relaxation_strength: 0.1
    length_scale: auto
```

config/fluctuating_hydrodynamics.yamlの既存`config`内へ追加する：

```yaml
  boundary_models:
    x_min: thermal_reservoir
    x_max: thermal_reservoir
    y_min: thermal_reservoir
    y_max: thermal_reservoir
    z_min: thermal_reservoir
    z_max: thermal_reservoir
```

外部雑音なしの比較では値を`no_external_noise`に切り替える。
周期面を指定した場合、その面のboundary_modelsは省略する。
旧numerics.boundary_conditionと面別boundary節を併記しない。
再スタート時もこの選択・reference_stateを明示的に維持する。SLFからの自動継承はしない。
input.datでは`fh_boundary_model`の6整数（0/1、xmin,xmax,ymin,ymax,zmin,zmax）に変換される。

### 離散化と保証範囲

内部と境界の同じ勾配・発散対を用いる。外部雑音なしでは境界を横切る勾配の行と
流束を除去する。熱浴では外部ゴースト位置に固定したreference_stateとの勾配を追加する。
差分距離はその流束起点のh_dであり、物理面からセル中心までの半幅を使う方式ではない。
外部low側起点の乱数番号は内部セル・反対側と独立にする。MPI分割面は物理境界と扱わない。
角では複数方向の外部状態を混合した仮想熱浴を作らず、各面に対応する勾配のみを使う。
非周期方向の格子幅／metricは鏡映延長された値を使い、周期折返しはしない。

均一温度・静止状態で線形化した粘性・熱伝導について、重み付き随伴関係と雑音共分散を検証する。
境界熱浴は保存量を領域外と交換するため、領域全体の運動量・エネルギーが一定とは限らない。
外部雑音なしの場合でも対流流束があるため、全ソルバーの総量は閉鎖系のようには保存されない。

### y両端の入射音波と熱浴

`delgado_dejoan_2008` は[境界条件仕様の4.4節](../numerics/NSE_BOUNDARY_CONDITIONS.md#44-y両端の音響無反射境界)に従い、
y方向の決定論的な対流・輸送の音響成分を置き換える。原論文の式(26)～(28)では入射波を局所的な応力雑音で駆動する。
本実装では熱浴を含む既存のランダム応力、その仕事、熱流束の増分をSSPRK3後に1回加える。
音響波専用の乱数は追加しない。`noise_enabled: false` でも両端の熱浴と決定論的な緩和を保つ。

一様・静止平衡での入射振幅を `A_in = [(p − p_e)/(ρ_e c) − (u_n − u_n,e)]/2` とすると、
[Delgado-Buscalioni & Dejoan (2008)](https://doi.org/10.1103/PhysRevE.78.046708) の式(32)による分散の目安は
`β θ_e/(2 ρ_e V*)` である。ここで e は外部状態、`V*` は無次元セル体積。
原論文の主な検証は等温1次元スタッガード格子で、注[35]でも格子配置による較正値の違いに言及している。
全エネルギーを解く3次元セル中心格子では、`delta_r: 0.4` で音響分散や全質量の分散が一致する保証はない。
[開放端の試験手順](NSE_TEMPORAL_PLANAR_JET.md#6-開発時の試験)に従い、緩和係数・格子幅・dt・観測時間への依存を確認する。
従来の特性緩和やWENOによる人工散逸に対する補償雑音は加えていない。

## WindowsとLinuxの実行手順

Windows / PowerShell（FrameWork直下）：

```powershell
python .\ScriptLibrary\RunEnvironment\prepare_environment.py .\ScriptLibrary\legacy\RunEnvironment\environment.nse_fluctuating.yaml --framework-root "$PWD" --dry-run
python .\ScriptLibrary\RunEnvironment\prepare_environment.py .\ScriptLibrary\legacy\RunEnvironment\environment.nse_fluctuating.yaml --framework-root "$PWD"
# 生成ログにある実行環境フォルダへ移動し、case.yamlとconfigの物理条件を確認後：
python .\tools\run_case.py --prepare
python .\tools\run_case.py --validate-only
python .\tools\run_case.py --build
python .\tools\run_case.py --run
```

Linux / bash：設計書の`select.source`を`framework_relative`、`select.target`を
`linux_gnu_mpi`へ変更し、出力先もLinux用に変更する。設計書をRunEnvironment内に
置いたまま、例えば`select.destination: local_generated`と
`destination.root: generated/nse_fluctuating`を指定する。

```bash
python3 ./ScriptLibrary/RunEnvironment/prepare_environment.py ./ScriptLibrary/legacy/RunEnvironment/environment.nse_fluctuating.yaml --framework-root "$PWD" --dry-run
python3 ./ScriptLibrary/RunEnvironment/prepare_environment.py ./ScriptLibrary/legacy/RunEnvironment/environment.nse_fluctuating.yaml --framework-root "$PWD"
# 生成された実行環境フォルダへ移動し、条件確認後：
python3 ./tools/run_case.py --prepare
python3 ./tools/run_case.py --validate-only
python3 ./tools/run_case.py --build
python3 ./tools/run_case.py --run
```

既存のResearchRunsには自動反映されない。更新版から実行環境を生成／更新し、
入力再生成とビルドが必要。実装変更だけで既存ケースの条件は変更しない。

### CUDA用の設計書

上記の生成コマンドでは、同じフォルダにある`environment.nse_fluctuating.cuda.yaml`を指定する。
既定は単一GPUであり、MPI＋CUDAには設計書の`parallel.use_mpi`を`true`に変更する。
`use_openmp: false`、`use_cuda: true`を維持する。profileはそれぞれ`cuda_single`、
`cuda_mpi`が自動選択される。LLNS自体はFFTライブラリを使用しない。
Linuxでは上記と同じtarget／出力先の変更が必要で、CUDA Toolkitと対応ホストコンパイラ、
MPI有効時はMPIライブラリも用意する。生成後の`run_case.py`の手順はCPU版と共通。
GPUの選択・MPI起動設定は[NSEビルド手順](../usage/NSE_BUILD_AND_RUN.md)も参照する。

## テスト

揺動流体力学を有効にする環境設計では、粘性モデルに `constant` または `sutherland` を選び、`fluctuating_hydrodynamics: true` とする。`uniform_rest` は密度と圧力が一様で流速がゼロの初期状態を生成し、均一静止状態からの短時間の雑音応答や統計試験に使用できる。`config/fluctuating_hydrodynamics.yaml` の `config.reference` に基準物理量を指定する。

`nse_mapped_fluctuating`はセル幅／KEEP6 metricの両方について、重み付き保存則と
線形化した運動量・熱の散逸／雑音共分散を検証する。
周期・全6面外部雑音なし・全6面熱浴・面別混在・x熱浴/yz周期を含む。
保存則の検査は閉じた輸送系に限り、熱浴では領域外との交換を許す。
`tests/check_mapped_fh.py`は5対流構成×2刻み方式×4実行構成の短時間比較・
CPU保存SLFからの再スタート（計80実行）を行う。Pythonは試験ドライバのみで、
流体演算は既存のFortran/CUDAソルバーで実行する。
FrameWork直下から実行する。実行ファイルの場所は実際のビルド先に合わせる。

Windows（PowerShell）：

```powershell
python SolverLibrary/NSE/tests/check_mapped_fh.py --cpu build/nse-positivity-cpu/bin/solver.exe --cuda build/nse-positivity-cuda/bin/nse_cuda.exe --mpi build/nse-positivity-mpi/bin/solver.exe --mpi-cuda build/nse-positivity-mpi-cuda/bin/nse_mpi_cuda.exe --work-dir build
```

Linux（bash）：

```bash
python3 SolverLibrary/NSE/tests/check_mapped_fh.py --cpu build/nse-positivity-cpu/bin/solver --cuda build/nse-positivity-cuda/bin/nse_cuda --mpi build/nse-positivity-mpi/bin/solver --mpi-cuda build/nse-positivity-mpi-cuda/bin/nse_mpi_cuda --work-dir build
```

MPI起動コマンドがPATHにない場合は`--mpiexec`に絶対パスを渡す。
無反射試験は同コマンドへ`--boundary-case no_external_noise`、
`--boundary-case thermal_reservoir`または`--boundary-case mixed`を追加する。
`--open-axis x`（y/zも可）でその方向のみ無反射、他は周期にできる。
既定の`--open-axis all`は全6面無反射。`--uniform`で等間隔版も試験できる。
4rankを1GPUで共有した開発試験であり、複数物理GPUやCUDA-aware直接通信の実機検証とは区別する。

2026-10-15検証：不等間隔の全周期、全6面外部雑音なし、全6面混在、x/y/z各方向のみ熱浴、
等間隔の全6面熱浴の計7条件で、各80実行（計560）の比較・再開が合格。
各条件は5対流構成×2時間刻み方式×4backend×通常/再開を含む。
CPU回帰37件、CUDA関連22件、MPI＋CUDA関連4件、FH入力・環境生成14件も合格。
これは短時間の数値一致と輸送FDTの検証であり、噴流の長時間統計・音響反射率の物理検証ではない。

`nse_fluctuating`は乱数既知解、平均・共分散・応力対称性・トレース、周期保存、
分割再現性、dtスケーリング、無効時不変性、線形化した運動量／熱の離散FDTを検証。
`nse_fluctuating_smoke`は入力読込みから3ステップの正常終了を検証する。
MPIビルドでは`nse_fluctuating_mpi_smoke`を2rank×2threadで実施する。
`nse_cuda_fluctuating_compare`と`nse_cuda_fh_zero_compare`は非一様場で4ステップの
CPU／CUDA一致を非零雑音／零雑音で検証する。`nse_cuda_fh_mpi_2`／`_4`は
2／4rank分割と単一領域CUDAの一致・周期保存を検証する。
MPIテストの登録には`NSE_ENABLE_MULTI_GPU_TESTS=ON`を指定する。
開発機では1GPUを共有して2／4rankを検証済み。物理的に異なる複数GPU間の
通信・性能は利用先の実機で別途検証すること。

Windows/Linux共通（ビルドディレクトリは実環境に合わせる）：

```text
ctest --test-dir build/nse-positivity-cpu -R fluctuating --output-on-failure
ctest --test-dir build/nse-positivity-mpi -R fluctuating --output-on-failure
ctest --test-dir build/nse-positivity-cuda -R "fluctuating|fh_zero" --output-on-failure
ctest --test-dir build/nse-positivity-mpi-cuda -R nse_cuda_fh_mpi --output-on-failure
```
