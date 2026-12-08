import os
"""扫描 SICdb data_float_h：统计全部 DataID 的行数/病例数，并把出入量、CRRT、体温相关信号导入 Postgres。"""
import io
import time

import pandas as pd
import psycopg2

SRC = os.path.join(os.environ["SICDB_DIR"], "data_float_h.csv.gz")
OUT_COUNTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "sicdb_float_dataid_counts.csv")
# 尿量、胃管、引流、CRRT、体温、每小时入量
KEEP = {725, 726, 2305, 2322, *range(2309, 2322), 723, 730, 731, 732, 2022, 3071, 709, 2200, 2201}

conn = psycopg2.connect(dbname="sicdb")
cur = conn.cursor()
cur.execute('DROP TABLE IF EXISTS sicdb.data_float_h_sub; CREATE TABLE sicdb.data_float_h_sub '
            '(caseid int, dataid int, "offset" int, val double precision, cnt double precision);')
conn.commit()

rows, cases = {}, {}
t0, n = time.time(), 0
reader = pd.read_csv(SRC, usecols=["CaseID", "DataID", "Offset", "Val", "cnt"], chunksize=5_000_000,
                     dtype={"CaseID": "int32", "DataID": "int32", "Offset": "int64", "Val": "float64", "cnt": "float64"})
for chunk in reader:
    n += len(chunk)
    for k, v in chunk.groupby("DataID").size().items():
        rows[k] = rows.get(k, 0) + v
    for k, s in chunk.groupby("DataID")["CaseID"].unique().items():
        cases.setdefault(k, set()).update(s.tolist())
    sub = chunk[chunk["DataID"].isin(KEEP)]
    if len(sub):
        buf = io.StringIO()
        sub[["CaseID", "DataID", "Offset", "Val", "cnt"]].to_csv(buf, index=False, header=False)
        buf.seek(0)
        cur.copy_expert('COPY sicdb.data_float_h_sub FROM STDIN WITH (FORMAT csv)', buf)
        conn.commit()
    print(f"{n:,} rows, {time.time() - t0:.0f}s", flush=True)

pd.DataFrame({"dataid": list(rows), "n_rows": list(rows.values()),
              "n_cases": [len(cases[k]) for k in rows]}).sort_values("n_cases", ascending=False).to_csv(OUT_COUNTS, index=False)
cur.execute('CREATE INDEX ON sicdb.data_float_h_sub (caseid, dataid, "offset");')
conn.commit()
print("done", n, flush=True)
