"""SICdb landmark 队列（出入量完整）在 Table 1 中的一列：全部患者（SICdb 无称重，不分组）。"""
import os

import pandas as pd
import psycopg2

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
os.makedirs(OUT, exist_ok=True)
d = pd.read_sql("SELECT * FROM fluidf.lm_cov",
                psycopg2.connect(dbname="sicdb"))
d = d[~(d["no_input72"] | d["no_output72"])].copy()
d["io_pct"] = 100 * d["net72_ml"] / (d["adm_wt_kg"] * 1000)


def med_iqr(x, fmt="{:.1f}"):
    x = x.dropna()
    return f"{fmt.format(x.median())} ({fmt.format(x.quantile(.25))}–{fmt.format(x.quantile(.75))})".replace("-", "−")


def pct(x):
    return f"{100 * x.fillna(False).astype(bool).mean():.1f}"


rows = [("N", f"{len(d):,}"),
        ("Age, years, median (IQR)", med_iqr(d["age"])),
        ("Male, %", pct(d["male"])),
        ("Severity, median (IQR) †", med_iqr(d["saps3"], "{:.0f}")),
        ("Admission weight, kg, median (IQR)", med_iqr(d["adm_wt_kg"])),
        ("Sepsis, %", pct(d["sepsis"])),
        ("Surgical admission, %", pct(d["surgical"])),
        ("Invasive ventilation before 72 h, %", pct(d["vent72"])),
        ("Vasopressor before 72 h, %", pct(d["vaso72"])),
        ("CRRT or dialysis before 72 h, %", pct(d["crrt72"])),
        ("Loop diuretic before 72 h, %", pct(d["loop72"])),
        ("Net balance 0–72 h, % of admission weight, median (IQR)", med_iqr(d["io_pct"])),
        ("28-day mortality, %", pct(d["death_28d"]))]
res = pd.DataFrame(rows, columns=["variable", "SICdb"])
print(res.to_string(index=False))
res.to_csv(os.path.join(OUT, "table1_sicdb_column.csv"), index=False, encoding="utf-8-sig")
