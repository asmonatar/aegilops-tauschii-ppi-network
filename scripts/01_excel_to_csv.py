from pathlib import Path
import pandas as pd

RAW_DIR = Path("data/raw")
excel = pd.ExcelFile(RAW_DIR / "mmc1.xlsx")

for sheet in excel.sheet_names:
  df = excel.parse(sheet)
  out_path = RAW_DIR / f"{sheet.strip()}.csv"
  df.to_csv(out_path, index=False)
  print(f"{sheet}: {len(df)} rows -> {out_path}")