# 星系團質量反演

[English](README.md) · [C 介面](lib/include/cmi/simple/simple.h) · [Python](bindings/python/README.md) · [TypeScript 與 WebAssembly](bindings/typescript/README.md)

這套 C11 函式庫用來比較兩種星系團質量估計結果。一種只使用重力透鏡觀測，另一種再加入投影逃逸速度。兩種語言的繫結共用同一套 C 核心，計算徑向質量剖面及其不確定性。

目前為研究用預覽版，獨立實作了 [Umetsu 等人（2025）](https://arxiv.org/abs/2505.04694) 的部分方法。尚未重現論文中 IllustrisTNG 或 Abell 2261 的結果，也未獲原作者或研究機構背書。

## 試用合成資料

在具備 C11 編譯器及 Python 開發標頭檔的環境中，從專案根目錄執行以下指令。

```sh
python3 -m pip install "./bindings/python[fits]"
python3 examples/compare.py
```

範例會計算兩種估計結果與已知質量剖面的差異。各徑向區間的標準差比值若大於一，表示加入速度資料後，該區間的後驗標準差變小。準確度和取樣收斂情形仍須分別檢查。

輸入資料須先完成校正與徑向分箱。目前只支援各測量誤差互相獨立的情況。即使只比較透鏡訊號，輸入檔仍須包含速度欄位。Python 可讀取 JSON 與本專案定義的 LENSPROF 1 FITS 表格。原始望遠鏡影像須另行處理。

詳見[編譯方式](README.md#build-the-native-library)、[物理單位與資料格式](docs/architecture.md)、[測試與有界模型檢查](docs/assurance.md)及 [MISRA 檢查範圍](MISRA.md)。授權條款請參閱 [NOTICE](NOTICE)。
