# KEEP/WENOハイブリッド対流流束 設計書

## 1. 目的

滑らかな領域では低散逸なKEEPを使い、圧縮を伴う圧力変化や密度の急変を検出した面では
WENO5-Z/Roeへ連続的に切り替える。各セルが別々に離散化を選ぶのではなく、
共有面に一つの混合流束を定義することで有限体積法の保存性を維持する。

CPU、MPI/OpenMP、単一GPU CUDA、MPI＋CUDAで同じ離散式と設定を使用する。

## 2. 入力設定

運用上の正本はcaseの`case.yaml`であり、対流方式は
`numerics.convective_scheme`へ指定する。`run_case.py --prepare`が生成する
`input.dat`では、対応する値が`&nse`ナムリストへ展開される。
新規のHITケースでは、[共通設計書](../../../../ScriptLibrary/RunEnvironment/environment.yaml)の `models.nse.simulation` で `scenario: hit` と `convection: hybrid_keep6_weno5z` を指定する。Pope初期スペクトルを併用する場合は同じ階層に `hit_spectrum: pope` を指定する。HITで `convection` を省略した場合は `keep6`、衝撃波系のシナリオで省略した場合はハイブリッドが選ばれる。
既存ケースでは下記の `numerics` を編集し、生成環境のルートで `python tools/run_case.py --prepare` を実行する。

旧`numerics.flux`と未使用だった`numerics.reconstruction`は受け付けない。
ハイブリッド以外を選んだ場合、`hybrid`以下の設定は計算にも生成後の
`input.dat`にも使用されない。

### case.yamlでハイブリッドを使う場合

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

### 生成後のinput.dat

```fortran
&nse
  convective_scheme = 'hybrid'
  hybrid_smooth_scheme = 'keep6'
  hybrid_shock_scheme = 'weno5z_roe'
  hybrid_sensor = 'ducros_pressure'
  hybrid_sensor_onset = 0.01
  hybrid_sensor_full = 0.10
/
```

### ハイブリッドを使わない場合

```fortran
&nse
  convective_scheme = 'keep6'
/
```

`convective_scheme`には次の値を指定できる。

| 値 | 計算方法 |
|---|---|
| `keep2` | 二次精度KEEP |
| `keep6` | 六次精度KEEP（既定値） |
| `weno5z_roe` | 五次精度WENO-Z再構築とRoe流束 |
| `hybrid` | センサーに基づく二つの面流束の連続混合 |

ハイブリッド専用項目は`convective_scheme`が`hybrid`のときだけ使用される。
このとき圧力センサーと密度差センサーを必ず併用する。密度差の判定は固定で、
`case.yaml`や`input.dat`に項目を追加する必要はない。既存のハイブリッド計算も
新しいソルバーで実行すると密度差に応じて混合率が変わる。

| 項目 | 既定値 | 意味 |
|---|---:|---|
| `hybrid_smooth_scheme` | `keep6` | 滑らかな領域で使う流束 |
| `hybrid_shock_scheme` | `weno5z_roe` | 衝撃波領域で使う流束 |
| `hybrid_sensor` | `ducros_pressure` | 圧縮と圧力曲率を使うセンサー |
| `hybrid_sensor_onset` | `0.01` | 圧力側の混合開始閾値 |
| `hybrid_sensor_full` | `0.10` | 圧力側の完全切替閾値 |

現在、二つの構成流束には`keep2`、`keep6`、`weno5z_roe`を指定できる。
推奨構成は既定値の`keep6`と`weno5z_roe`である。センサー閾値は無次元で、
必ず`0 <= hybrid_sensor_onset < hybrid_sensor_full`を満たす必要がある。

## 3. 混合則

面`i+1/2`で滑らか側流束を`F_s`、衝撃波側流束を`F_w`、
混合率を`alpha`とすると、保存流束は次式である。

```text
F_h(i+1/2) = (1 - alpha(i+1/2)) F_s(i+1/2)
             + alpha(i+1/2) F_w(i+1/2)
```

`alpha=0`では`hybrid_smooth_scheme`、`alpha=1`では
`hybrid_shock_scheme`となる。既定構成ではそれぞれKEEP6とWENO5-Z/Roeである。
一つの共有面に一つの`F_h`を保存し、隣接セルは同じ流束を逆符号で使うため、
混合率が空間的に変化しても保存性は失われない。

## 4. 面ごとのセンサー判定

### 4.1 Ducros-pressureセンサー

セルの圧力曲率と圧縮性Ducros係数を組み合わせる。

```text
kappa_p = abs(p(+1) - 2 p(0) + p(-1))
          / (p(+1) + 2 p(0) + p(-1) + epsilon)

D = min(div(u), 0)^2
    / (div(u)^2 + abs(curl(u))^2 + epsilon)

S_cell = clamp(kappa_p D, 0, 1)
S_face = max(S_left_cell, S_right_cell)
```

`min(div(u),0)`により圧縮領域だけを検出し、渦度が支配的な滑らかな乱流領域で
不要なWENO散逸が入りにくいようにする。面センサー値を二つの閾値間で正規化し、
三次smoothstepを適用する。

実装では発散と渦度をその最大絶対値で先に正規化してから二乗する。これにより
極めて小さい速度勾配でdenormalやunderflowフラグを不要に発生させない。

```text
x = clamp((S_face - onset) / (full - onset), 0, 1)
alpha_p = x^2 (3 - 2 x)
```

### 4.2 常時適用する密度差センサー

圧力・速度が一定でも、接触面などの密度変化を捉える。各面の法線方向に
対象面と前後2面ずつの計5面を調べる。例えば x 方向の面 `i+1/2` では
セル `i-2` から `i+3` の密度を使う。各密度の下限は `small_rho` とする。

```text
D(j+1/2) = abs(rho(j+1) - rho(j)) / (rho(j+1) + rho(j))
D_max = max(D(j+1/2), j = i-2 ... i+2)
y = clamp((D_max - 0.04) / (0.15 - 0.04), 0, 1)
alpha_rho = y^2 (3 - 2 y)
alpha = max(alpha_p, alpha_rho)
```

密度差の閾値は0.04と0.15で固定する。圧力側の閾値を変更しても密度差側は変わらない。
両方が開始閾値以下のときだけ滑らか側の流束となり、どちらか一方が完全切替閾値に
達すると衝撃波側の流束となる。実装では三次関数の単調性を使い、正規化した
二つの値の最大値に対して一度だけ三次関数を計算する。

等間隔・不等間隔とも同じ密度比と面数を使う。既存のゴーストセル3層で足りるため、
MPIの通信量やCUDAのホスト転送は増えない。大きな密度勾配を持つ滑らかな場でも
判定が作動し得るため、乱流統計を比較する際は使用したソルバーの版を記録する。

## 5. 実装構造と拡張方法

CPU側は次の三層に分離している。

1. `mod_convective_keep`と`mod_convective_weno5z_roe`が面流束APIを提供する。
2. `mod_convective_leaf_registry`が方式名から面流束を選ぶ。
3. `mod_convective_hybrid`がセンサーと混合だけを担当する。

新しい構成流束を追加するときは、保存形の面流束APIを実装し、
`mod_convective_leaf_registry`へ一つの分岐を登録する。ハイブリッド本体の
ループや混合式を変更する必要はない。

新しいセンサーを追加するときは、`mod_convective_hybrid`のセンサー選択部と
入力検証へ追加する。構成流束の登録とは独立している。

CUDA側も`nse_cuda_hybrid.cuh`内で構成流束選択、センサー、混合カーネルを
分離している。圧力側の設定値はC ABI経由で受け取り、密度差側はCPUと同じ固定値を使う。

## 6. 制約

- 必要なghostセルは三層である。
- 保存変数は`[rho, rho*u, rho*v, rho*w, rho*E]`の5変数を前提とする。
- 圧力側の閾値を下げると衝撃波側の流束を使う範囲が広がり得る。密度差側の判定は独立に働く。

## 7. 検証

自動テストでは次を確認する。

- 一定圧力の滑らかな場でハイブリッド流束がKEEP6と一致すること。
- 圧縮性圧力ジャンプで混合率が1となり、WENO5-Z/Roeと一致すること。
- 一定圧力・一定速度で密度差だけを与え、3方向の閾値・中間値・前後2面の範囲を確認すること。
- 等間隔と不等間隔で、接触面を含む場のCPUとCUDAの更新結果が一致すること。
- 周期領域における面流束差分の総和が丸め誤差範囲で0となること。
- CPUとCUDAのSSPRK3更新結果が一致すること。
- ハイブリッド設定を入力ファイルから読み、実計算が正常終了すること。
