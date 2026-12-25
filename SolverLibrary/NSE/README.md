# NSE SolverLibrary

単成分・5保存変数の圧縮性NSEを扱います。資料は[用途別一覧](docs/README.md)から選んでください。

- 不等間隔格子は本計算・SLF再スタート・後処理に接続済みです。[対応範囲](docs/numerics/NSE_NONUNIFORM_GRID.md)を確認してください。
- Landau–Lifshitz揺らぎはNSEの任意拡張です。不等間隔・周期／無反射境界に対応し、無反射面では外部雑音なし／粘性・熱伝導の熱浴モデルを選択できます。音響的な熱平衡の保証とは区別します。[仕様](docs/physics/NSE_FLUCTUATING_HYDRODYNAMICS.md)
- 詳細反応機構の新規開発先は独立した[ReactingFlow](../ReactingFlow/README.md)です。
- 既存の多成分Stage 0〜10は互換・比較用として維持しています。下記の多成分profile表はこの旧系列のものです。[旧系列の案内](docs/legacy-multicomponent/NSE_MULTICOMPONENT_ROADMAP.md)
- Windows／Linuxの操作は[コマンド対応表](../../docs/WINDOWS_LINUX_COMMANDS.md)を参照してください。

以前の冒頭にあった段階別説明は[開発履歴](docs/history/DEVELOPMENT_HISTORY.md)へ移しました。

MPI＋CUDAで分散HIT初期化またはPetersen–Livescu forcingを使う場合は、
[`docs/parallel/NSE_CUFFTMP.md`](docs/parallel/NSE_CUFFTMP.md)の`cuda_mpi_cufftmp`手順を参照してください。

MPI/OpenMP、単一GPU CUDA、またはMPI＋CUDAマルチGPUで実行する、5保存変数の三次元圧縮性
Navier-Stokesソルバーです。全backendの面別周期／特性無反射／鏡像境界、SSPRK3、KEEP/WENO系の対流流束、
6次精度粘性項、Taylor-Green/HIT初期条件、Petersen-Livescu Forcingをモジュール化しています。

## 最初に読む文書

- 粘性・熱伝導（Sutherlandが既定）: [設定と温度の単位](docs/physics/NSE_TRANSPORT.md)

- SLFのFFT解析（密度・圧力・速度）: [手順と正規化](docs/postprocess/NSE_SLF_FFT.md)
- ソルバー全体仕様・無次元化: [`docs/overview/NSE_SOLVER_SPECIFICATION.md`](docs/overview/NSE_SOLVER_SPECIFICATION.md)
- 境界条件（全backendの面別周期／無反射／鏡像）: [`docs/numerics/NSE_BOUNDARY_CONDITIONS.md`](docs/numerics/NSE_BOUNDARY_CONDITIONS.md)
- 生成・ビルド・実行: [`docs/usage/NSE_BUILD_AND_RUN.md`](docs/usage/NSE_BUILD_AND_RUN.md)
- 対流ハイブリッド: [`docs/numerics/NSE_HYBRID_FLUX.md`](docs/numerics/NSE_HYBRID_FLUX.md)
- CUDA対応範囲: [`docs/parallel/NSE_CUDA.md`](docs/parallel/NSE_CUDA.md)
- モジュール設計と拡張: [`docs/overview/NSE_MODULE_DESIGN.md`](docs/overview/NSE_MODULE_DESIGN.md)
- WENO5-Z/Roe: [`docs/numerics/NSE_WENO5Z_ROE.md`](docs/numerics/NSE_WENO5Z_ROE.md)
- HITと分散FFT: [`docs/physics/NSE_HIT_DISTRIBUTED_FFT.md`](docs/physics/NSE_HIT_DISTRIBUTED_FFT.md)
- Forcing: [`docs/physics/NSE_FORCING.md`](docs/physics/NSE_FORCING.md)
- 乱流統計: [`docs/postprocess/NSE_TURBULENCE_STATISTICS.md`](docs/postprocess/NSE_TURBULENCE_STATISTICS.md)
- 保存済み乱流場の配置: [`docs/physics/NSE_IMPORTED_TURBULENCE.md`](docs/physics/NSE_IMPORTED_TURBULENCE.md)
- 平面衝撃波と保存乱流の干渉: [`docs/physics/NSE_SHOCK_TURBULENCE_INTERACTION.md`](docs/physics/NSE_SHOCK_TURBULENCE_INTERACTION.md)
- 有限高圧室の衝撃波管と保存乱流の干渉: [`docs/physics/NSE_SHOCK_TUBE_TURBULENCE_INTERACTION.md`](docs/physics/NSE_SHOCK_TUBE_TURBULENCE_INTERACTION.md)
- 多成分反応流の面別境界と出力（Stage 7）: [`docs/legacy-multicomponent/NSE_MULTICOMPONENT_REACTIVE_BOUNDARIES.md`](docs/legacy-multicomponent/NSE_MULTICOMPONENT_REACTIVE_BOUNDARIES.md)

## 対応プロファイル

| profile | 実行方式 | 主な用途 |
|---|---|---|
| `cpu_mpi` | MPI + OpenMP | Taylor-Green、汎用CPU計算 |
| `cpu_mpi_2decomp_fftw` | MPI + 2DECOMP&FFT | HIT初期化、分散FFT Forcing |
| `cuda_single` | 単一GPU | CUDAによる時間発展、cuFFT HIT/Forcing |
| `cuda_mpi` | MPI + CUDA | 1 rank＝1 GPUのy-z分割時間発展 |
| `cuda_mpi_cufftmp` | MPI + CUDA + cuFFTMp | 分散HIT初期化、分散FFT Forcing |

多成分拡張では次の独立profileを使用します。

| profile | 実行方式 | 主な用途 |
|---|---|---|
| `cpu_serial_foundation` | CPU逐次 | Stage 0状態・provider契約 |
| `cpu_serial_passive_scalar` | CPU逐次 | Stage 1保存形周期パッシブスカラー移流 |
| `cpu_serial_inviscid` | CPU逐次 | Stage 2非反応・非粘性多成分Euler流 |
| `cpu_serial_thermally_perfect` | CPU逐次 | Stage 3 NASA-7熱的完全混合気体 |
| `cpu_serial_viscous` | CPU逐次 | Stage 4拡散・粘性・熱伝導 |
| `cpu_serial_reactor` | CPU逐次 | Stage 5断熱・定容0次元有限反応速度化学 |
| `cpu_serial_reactive` | CPU逐次 | Stage 6 Strang分割反応性多成分Navier--Stokes |
| `cpu_serial_reactive_boundaries` | CPU逐次 | Stage 7反応衝撃波管・面別物理境界・時系列出力 |

新規cloneではFrameWorkモノレポと`2decomp-fft`サブモジュールをまとめて取得します。

Windows（PowerShell）:

```powershell
git clone --recurse-submodules https://github.com/chanken0901/framework.git FrameWork
Set-Location .\FrameWork
```

Linux（bash）:

```bash
git clone --recurse-submodules https://github.com/chanken0901/framework.git FrameWork
cd FrameWork
```

## 対流流束

CPU/MPI/OpenMP版、単一GPU CUDA版、MPI＋CUDA版で、次の4方式を実行時に選択できます。

| 設定値 | 内容 |
|---|---|
| `keep2` | 2次精度KEEP |
| `keep6` | 6次精度KEEP（既定） |
| `weno5z_roe` | 特性空間の5次精度WENO-Z再構築 + Roe流束 |
| `hybrid` | Ducros-pressureと密度差の両センサーでKEEP/WENOを連続混合 |

全領域でWENO5-Z/Roeを使う場合:

```yaml
numerics:
  convective_scheme: weno5z_roe
```

滑らかな領域をKEEP6、衝撃波領域をWENO5-Z/Roeにする場合:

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

対流流束の選択項目は`numerics.convective_scheme`だけです。
`convective_scheme: keep6`ではWENO計算を行いません。非ハイブリッド方式では
`hybrid`以下の値は計算にも生成後の`input.dat`にも使用されません。
旧`numerics.flux`、旧`numerics.reconstruction`、`keep`や`weno`単独の名前は
入力できません。各方式は3層のghostセルを使います。

## 粘性項と時間積分

`central6`は、一定粘性係数のNewton流体、Stokesの仮定、Fourier熱伝導を
6次精度中心差分で評価します。`none`で粘性項を無効化できます。
どちらもCPU版、単一GPU版、MPI＋CUDA版に対応します。

```yaml
physics:
  nse:
    reynolds_number: 100.0
    prandtl_number: 0.72

numerics:
  viscous_scheme: central6
  time_integrator: ssprk3
```

境界条件は`boundary.faces`で6物理面を指定する。CPU/MPI/OpenMP、単一GPU CUDA、
MPI＋CUDAのすべてで`periodic`、`non_reflecting`、`reflective`を使用できる。
`reflective`は法線運動量だけを反転する自由滑り・断熱の鏡像条件であり、no-slip壁ではない。
旧`numerics.boundary_condition: periodic`も、`boundary`がない既存ケースに限り受理する。

自動時間刻みは対流CFL条件と拡散安定条件を併用します。

## 最短実行例

通常は`ScriptLibrary/RunEnvironment`から生成した実行環境で次を実行します。

```powershell
python .\tools\run_case.py --prepare
python .\tools\run_case.py --validate-only
python .\tools\run_case.py --build
python .\tools\run_case.py --run
```

Linux（bash）:

```bash
python3 ./tools/run_case.py --prepare
python3 ./tools/run_case.py --validate-only
python3 ./tools/run_case.py --build
python3 ./tools/run_case.py --run
```

最終出力後に次が表示されれば正常終了です。

```text
NSE calculation completed successfully: step=<final step>, time=<final time>
```

SLFをParaView用に変換する場合:

```powershell
python .\tools\postprocess_case.py
```

Linux（bash）:

```bash
python3 ./tools/postprocess_case.py
```

## ソース構成

| ディレクトリ | 内容 |
|---|---|
| `src/common` | 精度、定数、共通設定、モデル設定 |
| `src/grid`, `src/field` | FVM格子と保存変数 |
| `src/init`, `src/forcing` | 初期条件とForcing |
| `src/boundary` | 境界条件 |
| `src/numerics` | 対流、再構築、Riemann solver、粘性、空間演算 |
| `src/time` | 時間積分 |
| `src/gpu` | CUDAバックエンド |
| `src/io`, `src/mpi`, `src/main` | 入出力、MPI、実行制御 |
| `config` | NSE単体YAMLビルド設計 |
| `tests` | CPU、MPI、CUDA回帰テスト |

CMake、`solver_manifest.yaml`、`config/module_catalog.yaml`が同じ現行ソース構成を参照します。
