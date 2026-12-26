# 粘性係数・熱伝導係数の設定

通常の単成分NSEでは、指定を省略すると**サザーランド（Sutherland）モデル**を使います。
粘性係数は流体の「変形しにくさ」、熱伝導係数は「温度差による熱の伝わりやすさ」を表します。
どちらも各位置・各時刻の温度から計算します。`viscous_scheme: none`の場合は粘性・熱伝導を計算しません。

## 入力する場所

ケースの`case.yaml`で`physics`→`nse`の下を編集します。空白の字下げを保ってください。

```yaml
physics:
  nse:
    viscous_scheme: central6
    reynolds: 1600.0
    prandtl: 0.72
    viscosity_model: sutherland
    viscosity_temperature_ref: 1.0
    sutherland_ratio: 0.4041735310269083
```

最後の3項目は省略可能です。上記が既定値です。`input.dat`を直接編集する場合も、
`&nse`内で同じ名前を使います（例：`viscosity_model = 'sutherland'`）。
`constant`を指定すると、従来の一定粘性・一定熱伝導に戻せます。

## 温度と計算式

ソルバーの温度は`theta = p/rho`です。**ケルビンの値をそのまま入力するものではありません。**
物理温度との関係は`theta = R_specific * T_physical / U_ref^2`です。
`viscosity_temperature_ref`には、基準とする物理温度に対応する`theta`を指定します。

```text
r = theta / viscosity_temperature_ref
s = sutherland_ratio = S_physical / T_ref_physical

mu(theta) = (1/Re) * r^(3/2) * (1+s)/(r+s)
kappa(theta) = mu(theta) * gamma / ((gamma-1)*Pr)
q_heat = -kappa(theta) * grad(theta)
```

ここでmu、kappaは無次元係数です。`Re`は基準温度での粘性に対応し、
その温度では`mu = 1/Re`です。動粘性係数は`nu = mu/rho`であり、muとは異なります。
`Pr`（プラントル数）と`gamma`（比熱比）は一定です。
熱伝導係数は独立したSutherland式ではなく、**一定Prを介してmuと同じ温度依存性**を持ちます。

空気を想定した既定値`s = 110.4/273.15`では、基準温度273.15 Kでのmuが1/Reとなります。
この温度を`theta=1`に対応させる設定が既定です。別の無次元化を使う場合は基準thetaを変更してください。
例えば初期状態が`rho=1, p=1/gamma`で、その初期温度でmu=1/Reとしたい場合、
`viscosity_temperature_ref: 0.7142857142857143`（gamma=1.4）とします。
物理的な基準温度も変更する場合は`s`も変更します。別の気体には、その気体に適した定数が必要です。
参考：[SU2の空気のSutherland設定例](https://github.com/su2code/Tutorials/blob/master/multiphysics/steady_cht/flow_cylinder.cfg)。

一定値の場合の式は`mu=1/Re`、`kappa=gamma/((gamma-1)*Re*Pr)`です。

## 計算・再開時の動作

- CPUとCUDAの`central6`（等間隔・不等間隔格子）と`fv2`（`sinh` または `atanh` の不等間隔格子）に実装しています。温度依存係数を応力・熱流束の内側に入れて評価します。
- 自動時間刻みは温度による粘性増加を考慮します。固定時間刻みでは、設定した刻みの安定性を確認してください。
- 新しいSLF保存ファイルは`NSEPAR2`にモデル名、基準theta、sを保存します。再開時は保存元の物理設定を引き継ぎます。
- 旧形式`NSEPAR1`は、過去の計算を再現するためconstantとして読みます。省略時の新しい既定値より、保存元設定が優先します。
- Landau–Lifshitz揺らぎ拡張では、決定論的輸送と雑音の振幅に同じ局所粘性・熱伝導係数を使います。`sutherland`と`constant`を選択できます。
- 旧多成分モデル・ReactingFlowは別の実装です。この設定の対象は通常の単成分NSEです。

## Reynolds数を比較するとき

Sutherlandでは実際の局所粘性が1/Reと一致するのは基準温度だけです。
HIT初期条件やforcingのMach数・Reynolds数からの目標換算、従来の乱流統計ツールには、
基準粘性1/Reを使う尺度・推定値が含まれます。温度が変化した計算でそれらを実際の局所粘性・局所散逸率と解釈しないでください。
一定粘性の既往結果との厳密な比較にはconstantを指定します。
Watanabe forcingのソルバー内散逸診断は、局所温度に応じたmuを使います。
