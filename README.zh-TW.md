# 星系團質量反演

[English](README.md) · [線上實驗室](https://cluster-mass-inversion.biglup.io/) · [各語言範例](https://cluster-mass-inversion.biglup.io/#library) · [C 介面](lib/include/cmi/cmi.h) · [語言繫結與安裝](#語言繫結與安裝)

這套 C11 函式庫用來比較兩種星系團質量估計結果。一種只使用重力透鏡觀測，另一種再加入投影逃逸速度。四種語言的繫結共用同一套 C 核心，可進行前向預測、計算球內質量與宇宙學距離。在 0.1.0 發行版中，後驗取樣與不確定性區間由 Python 與 TypeScript 提供。本開發分支已將取樣、質量區間、共變異數及 NFW 擬合等功能加入 Rust 與 Julia，詳見[各語言功能對照](bindings/README.md#scientific-operations)。

本專案供研究使用，獨立實作了 [Umetsu 等人（2025）](https://doi.org/10.3847/1538-4357/aded91) 的 CLUMI+ 徑向反演方法，並採用 [Umetsu 等人（2016）](https://doi.org/10.3847/0004-637X/821/2/116) 的共變異數計算方法。尚未重現論文中 IllustrisTNG 或 Abell 2261 的結果，也未獲原作者或研究機構背書。

## 試用合成資料

在[線上實驗室](https://cluster-mass-inversion.biglup.io/#laboratory)中，可用合成資料比較單用重力透鏡與加入逃逸速度後的質量估計結果。另有 Abell 2261 範例，可將四筆已發表的投影質量測量值與球對稱暗物質暈模型比較。

請在 Python 虛擬環境中安裝支援 FITS 的 [PyPI 發行版](https://pypi.org/project/cluster-mass-inversion/0.1.0/)，再從專案根目錄執行範例。

```sh
python3 -m pip install "cluster-mass-inversion[fits]==0.1.0"
python3 examples/compare.py
```

範例會計算兩種估計結果與已知質量剖面的差異。各徑向區間的標準差比值若大於一，表示加入速度資料後，該區間的後驗標準差變小。準確度和取樣收斂情形仍須分別檢查。

輸入資料須先完成校正與徑向分箱。目前只支援各測量誤差互相獨立的情況。即使只比較透鏡訊號，輸入檔仍須包含速度欄位。Python 可讀取 JSON 與本專案定義的 LENSPROF 1 FITS 表格。原始望遠鏡影像須另行處理。

詳見[編譯方式](README.md#native-c)、[物理單位與資料格式](docs/architecture.md)、[測試與有界模型檢查](docs/assurance.md)及 [MISRA 檢查範圍](MISRA.md)。C 函式庫及四種語言的套件均採用 [Apache 2.0 授權條款](LICENSE)，相關聲明請參閱 [NOTICE](NOTICE)。

## 解讀範例結果

![合成星系團的收斂度、標準化殘差、精確度變化及球內累積質量。最外側區間的精確度提高 16.2%，部分相鄰速度取樣點之間的累積質量卻下降。](docs/figures/profile.svg)

此合成案例的整體相對誤差（式 40）由 **0.3431 降至 0.3343**。A 圖比較收斂度真值和兩種擬合的雙權重位置估計值（biweight）。B 圖將估計值與真值之差除以各自的後驗標準差 σ。為方便閱讀，A、B 兩圖的標記略向左右錯開。C 圖顯示精確度（1/σ）的變化，最外側區間提高 **16.2%**。A 至 C 圖皆以對數刻度標示各區間不等距的外半徑。D 圖顯示聯合擬合在各速度取樣半徑上的球內累積質量雙權重估計值。誤差棒和陰影表示邊際後驗分布的第 16 至第 84 百分位數。安裝 Python 繫結後，可執行[繪圖程式](examples/profile_figure.py)重製此圖。

在[九個合成暗物質暈的 72 次配對雜訊試驗](docs/validation.md)中，聯合擬合的平均相對誤差由 0.1684 降至 0.1661，但只有 **36 次**優於單用透鏡資料的擬合。與保留正值限制的對照擬合相比，則有 **52 次**誤差較小。平均改善幅度以質量最低的一組最大。

聯合擬合除了納入速度觀測，還要求每個速度取樣半徑上的球內累積質量和重力位能井深度皆為正值。圖中的差異同時反映這兩項變化。要單獨評估速度殘差項的影響，可用[相同限制的對照擬合](docs/architecture.md#model-options)，只移除速度殘差項。即使符合正值限制，球內累積質量仍可能隨半徑增加而減少。在各自的 4,000 次聯合擬合後驗取樣中，弱透鏡範例有 3,821 次、四通道範例有 2,302 次在相鄰速度取樣點之間出現質量下降。作物理解釋前，請檢查[各球殼的質量與獨立半徑網格上的結果](docs/architecture.md#spherical-diagnostics)。

## 從收斂度估計暗物質暈參數

[球對稱 NFW 模型](docs/halo.md)可給出質量和濃度的條件最小平方法估計值，或以對數均勻先驗計算邊際後驗區間。兩種方法都固定共變異數矩陣。請提供臨界密度、大尺度結構與內在散布的共變異數矩陣，也可利用[收斂度角功率譜與散布模型](docs/scatter.md)計算後兩項。

詳見[方程式與實作範圍](docs/architecture.md#equation-coverage)、[來源星系與距離校正](docs/cosmology.md)及[已發表的孔徑質量與尚缺的觀測資料](docs/reference-data.md)。升級後請從原始精簡輸入重新產生[預先計算的 C 緩衝區](docs/architecture.md#simple-c-interface)。

## 語言繫結與安裝

[GitHub 上的 0.1.0 研究版](https://github.com/Biglup/cluster-mass-inversion/releases/tag/v0.1.0)提供四種語言的套件與 SHA-256 校驗碼。[四種語言的完整範例](README.md#predict-an-escape-amplitude)使用相同的合成資料與固定參數，在 2.5 Mpc/h 處預測的投影逃逸速度振幅皆為 **629.627 km/s**。輸入的模擬觀測值為 **900 ± 100 km/s**。這個範例只做前向預測，沒有擬合參數。

| 語言與使用說明 | 套件來源 | 安裝 0.1.0 版 | 範例 |
| --- | --- | --- | --- |
| [Python](bindings/python/README.md) | [PyPI](https://pypi.org/project/cluster-mass-inversion/0.1.0/) | `python3 -m pip install cluster-mass-inversion==0.1.0` | [predict.py](bindings/python/examples/predict.py) |
| [TypeScript / JavaScript](bindings/typescript/README.md) | [npm](https://www.npmjs.com/package/@biglup/cluster-mass-inversion) | `npm install @biglup/cluster-mass-inversion@0.1.0` | [predict.mjs](bindings/typescript/examples/predict.mjs) |
| [Rust](bindings/rust/README.md) | [crates.io](https://crates.io/crates/cluster-mass-inversion/0.1.0) | `cargo add cluster-mass-inversion@=0.1.0` | [predict.rs](bindings/rust/examples/predict.rs) |
| [Julia](bindings/julia/README.md) | [General 註冊申請](https://github.com/JuliaRegistries/General/pull/181570) | 從已簽署的版本標籤安裝，指令如下 | [predict.jl](bindings/julia/examples/predict.jl) |

PyPI 提供 Linux x86_64（glibc 2.35 以上）與 macOS arm64（11 以上）的 CPython 3.11 至 3.13 wheel 檔。從原始碼編譯需要 C11 編譯器與 Python 開發標頭檔。npm 套件內含 WebAssembly，可在 Node.js 18 以上版本或現代瀏覽器執行。Rust 需要 1.85 以上版本、C11 編譯器與封存工具，請在 Cargo 專案中執行安裝指令。

使用 Julia 1.10 以上版本時，請在 Linux 或 macOS 上備妥相容於 GCC 的 C11 編譯器，並在 Julia 專案中執行下列指令。此安裝方式不依賴 General 的審查進度。

```julia
using Pkg
Pkg.add(url="https://github.com/Biglup/cluster-mass-inversion.git", subdir="bindings/julia", rev="v0.1.0")
Pkg.build("ClusterMassInversion")
```
