# 数据可得性

## NHANES（公开）

| 内容 | 地址 |
|---|---|
| 周期 XPT | https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/default.aspx |
| 2005–2006 | https://wwwn.cdc.gov/nchs/nhanes/search/datapage.aspx?Component=Examination&CycleBeginYear=2005 |
| 2017–2018 | https://wwwn.cdc.gov/nchs/nhanes/search/datapage.aspx?Component=Examination&CycleBeginYear=2017 |
| 2019 Linked Mortality | https://www.cdc.gov/nchs/data-linkage/mortality-public.htm |

需要 63 个 XPT（7 周期 × 9 类）+ 7 个 MORT dat。

## 中国 LIS（受控）

18 个导出 CSV（约 1.5 GB，14,761,983 行）**不可公开**：
含姓名、年龄、科室、诊断，属患者可识别信息。

**提供**：
1. 全部脚本（本包）
2. **聚合结果** `results/lis_*.json`（无个体记录）
3. 数据字典（`DATA_DICTIONARY.md`）

**不提供**：原始 CSV。复现 LIS 部分需经所属医院伦理与数据管理审批。

## 复现边界

| 部分 | 评审人能否独立跑 |
|---|---|
| NHANES 全部（N01–N28b） | **能**（公开数据 + 本包） |
| LIS 全部（L01–L21） | **不能**（受控数据）；可用打包的聚合结果核对 |
