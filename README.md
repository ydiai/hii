# sparam-check

讀取 4-port 差動通道的 Touchstone（`.s4p`），自動完成：

- 單端 → mixed-mode 轉換（SDD11、SDD21、SCD21）
- 與限制線比較，輸出 PASS / FAIL、最差 margin 和發生頻率
- TDR 阻抗曲線
- NRZ 眼圖（不含 TX/RX 等化）
- Markdown 報告 + 圖；有任何 FAIL 時 exit code = 1，可接 CI

![plots](docs/report.png)

## 使用

```bash
pip install -r requirements.txt
python -m sparam_check data/via_stub.s4p data/backdrilled.s4p
```

結果在 `out/`。其他參數：

| 參數 | 說明 |
|---|---|
| `--limits limits.json` | 限制線（GHz, dB 折線） |
| `--port-order 12_34` / `13_24` | 檔案的 port 編號方式。`12_34`：1、2 是輸入 P/N；`13_24`：1→2 是直通 |
| `--rate 32` | 眼圖資料率（Gb/s） |

## 範例案例：過孔 stub 與背鑽

8 吋差動 stripline，兩端各一個過孔。比較 stub 2.2 mm 與背鑽後剩 0.2 mm。

| | 有 stub | 背鑽後 |
|---|---|---|
| SDD21 @ 16 GHz | -32.9 dB | -6.8 dB |
| SDD21 / SDD11 判定 | FAIL | PASS |
| 眼高（輸入擺幅 2.0） | 0.002 | 0.943 |

**原因**：開路 stub 在四分之一波長處等效短路，`f = c / (4 · L · √εr)`。
L = 2.2 mm、εr = 3.7 時約 17.7 GHz，和模擬的凹陷位置一致，
而且靠近 32 GT/s 的 Nyquist 頻率（16 GHz）。背鑽把共振推到遠高於使用頻段。

## 限制（請先看）

- `data/` 是 `scripts/make_examples.py` 用**解析模型產生的合成資料**，不是量測，也不是 3D EM 模擬。
- 過孔只用焊盤電容 + 開路 stub 近似；沒有串擾、銅粗糙度、玻纖效應。
- `limits.json` 是**示範用數值**，不是 PCI-SIG 或任何產品規格。
- 背鑽案例的 SDD11 只有 0.14 dB margin，下一步可以改善焊盤電容（anti-pad）。
- TDR 由頻域資料加窗轉換而來，解析度受最高頻率限制，不等於實際儀器量測。

## 測試

```bash
python -m pytest -q
```
