# 星系團質量反演

[English](README.md) · [C 介面](lib/include/cmi/cmi.h) · [Python](bindings/python/README.md) · [TypeScript 與 WebAssembly](bindings/typescript/README.md)

這套 C11 函式庫用來比較兩種星系團質量估計結果。一種只使用重力透鏡觀測，另一種再加入投影逃逸速度。各語言的繫結共用同一套 C 核心，計算徑向質量剖面及其不確定性。

本專案供研究使用，獨立實作了 [Umetsu 等人（2025）](https://doi.org/10.3847/1538-4357/aded91) 的 CLUMI+ 徑向反演方法，並採用 [Umetsu 等人（2016）](https://doi.org/10.3847/0004-637X/821/2/116) 的共變異數計算方法。尚未重現論文中 IllustrisTNG 或 Abell 2261 的結果，也未獲原作者或研究機構背書。

## 試用合成資料

請在 Python 虛擬環境中安裝支援 FITS 的 [PyPI 發行版](https://pypi.org/project/cluster-mass-inversion/0.1.0/)，再從專案根目錄執行範例。

```sh
python3 -m pip install "cluster-mass-inversion[fits]==0.1.0"
python3 examples/compare.py
```

範例會計算兩種估計結果與已知質量剖面的差異。各徑向區間的標準差比值若大於一，表示加入速度資料後，該區間的後驗標準差變小。準確度和取樣收斂情形仍須分別檢查。

輸入資料須先完成校正與徑向分箱。目前只支援各測量誤差互相獨立的情況。即使只比較透鏡訊號，輸入檔仍須包含速度欄位。Python 可讀取 JSON 與本專案定義的 LENSPROF 1 FITS 表格。原始望遠鏡影像須另行處理。

詳見[編譯方式](README.md#native-c)、[物理單位與資料格式](docs/architecture.md)、[測試與有界模型檢查](docs/assurance.md)及 [MISRA 檢查範圍](MISRA.md)。C 函式庫及 Python 和 TypeScript 套件均採用 [Apache 2.0 授權條款](LICENSE)，相關聲明請參閱 [NOTICE](NOTICE)。

## 解讀範例結果

![合成星系團的徑向收斂度和後驗標準差變化](docs/figures/profile.svg)

上圖比較已知的收斂度剖面與兩種反演結果。整體相對誤差由 0.3431 降至 0.3343。下圖顯示各區間的後驗標準差變化。八個區間的標準差降低，三個區間則增加。最外側區間的標準差 σ 降低 14.0%，相當於精確度 1/σ 提高 16.2%。這是單一合成案例，無法代表實際觀測的準確度。

聯合擬合除了納入速度觀測，還要求每個速度取樣半徑上的球內累積質量和重力位能井深度皆為正值。要單獨評估速度資料的影響，可用[相同限制的對照擬合](docs/architecture.md#model-options)，只移除速度殘差項。即使符合正值限制，球內累積質量仍可能隨半徑增加而減少。在各自的 4,000 次聯合擬合後驗取樣中，弱透鏡範例有 3,821 次、四通道範例有 2,302 次在相鄰速度取樣點之間出現質量下降。作物理解釋前，請檢查[各球殼的質量與獨立半徑網格上的結果](docs/architecture.md#spherical-diagnostics)。

## 從收斂度估計暗物質暈參數

[球對稱 NFW 模型](docs/halo.md)可給出質量和濃度的條件最小平方法估計值，或以對數均勻先驗計算邊際後驗區間。兩種方法都固定共變異數矩陣。請提供臨界密度、大尺度結構與內在散布的共變異數矩陣，也可利用[收斂度角功率譜與散布模型](docs/scatter.md)計算後兩項。

詳見[方程式與實作範圍](docs/architecture.md#equation-coverage)、[來源星系與距離校正](docs/cosmology.md)及[已發表的孔徑質量與尚缺的觀測資料](docs/reference-data.md)。升級後請從原始精簡輸入重新產生[預先計算的 C 緩衝區](docs/architecture.md#simple-c-interface)。

## 語言繫結與安裝

[GitHub 上的 0.1.0 研究版](https://github.com/Biglup/cluster-mass-inversion/releases/tag/v0.1.0)提供四種語言的套件。Python 套件已發布至 PyPI。TypeScript 套件可從 [npm](https://www.npmjs.com/package/@biglup/cluster-mass-inversion) 安裝。

```sh
python3 -m pip install cluster-mass-inversion==0.1.0
npm install @biglup/cluster-mass-inversion@0.1.0
```

PyPI 提供適用於 Linux x86_64 與 macOS arm64 的 CPython 3.11、3.12、3.13 wheel 檔。其他平台可使用 C11 編譯器和 Python 開發標頭檔從原始碼編譯。

[Rust 1.85](bindings/rust/README.md) 繫結可從 [crates.io](https://crates.io/crates/cluster-mass-inversion/0.1.0) 安裝。[Julia 1.10](bindings/julia/README.md) 繫結可依[安裝說明](bindings/README.md) 從已簽署的版本標籤安裝。兩者皆可準備輸入資料、進行前向預測、計算球內質量與宇宙學距離。後驗取樣請使用 Python 或 TypeScript。
