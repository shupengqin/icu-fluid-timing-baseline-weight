import os
"""SICdb：从 laboratory.csv.gz 中只导入乳酸、肌酐、白蛋白（landmark 模型协变量）。"""
import io

import pandas as pd
import psycopg2

SRC = os.path.join(os.environ["SICDB_DIR"], "laboratory.csv.gz")
KEEP = {454: "lactate", 465: "lactate", 657: "lactate", 367: "creatinine", 368: "creatinine",
        171: "albumin", 287: "albumin"}

conn = psycopg2.connect(dbname="sicdb")
cur = conn.cursor()
cur.execute('DROP TABLE IF EXISTS sicdb.lab_sub; CREATE TABLE sicdb.lab_sub '
            '(caseid int, labid int, "offset" int, val double precision);')
conn.commit()
n = 0
for chunk in pd.read_csv(SRC, usecols=["CaseID", "LaboratoryID", "Offset", "LaboratoryValue"], chunksize=5_000_000):
    sub = chunk[chunk["LaboratoryID"].isin(KEEP.keys()) & chunk["LaboratoryValue"].notna()]
    n += len(sub)
    buf = io.StringIO()
    sub[["CaseID", "LaboratoryID", "Offset", "LaboratoryValue"]].to_csv(buf, index=False, header=False)
    buf.seek(0)
    cur.copy_expert("COPY sicdb.lab_sub FROM STDIN WITH (FORMAT csv)", buf)
    conn.commit()
cur.execute('CREATE INDEX ON sicdb.lab_sub (caseid, labid, "offset");')
conn.commit()
print("loaded rows:", n)
