import os
"""把 SICdb 的小表从 $SICDB_DIR/*.csv.gz 导入本地 Postgres（sicdb 库，sicdb 模式）。"""
import gzip
import time

import psycopg2

SRC = os.environ["SICDB_DIR"]
DDL = {
    "data_range": "id bigint, caseid int, dataid int, \"offset\" int, offsetend int, data text",
    "medication": "id bigint, caseid int, patientid int, drugid int, \"offset\" int, offsetdrugend int, "
                  "issingledose int, amount double precision, amountperminute double precision, givenstate int",
    "unitlog": "id bigint, caseid int, patientid int, logstate int, \"offset\" int, hospitalunit int",
}

conn = psycopg2.connect(dbname="sicdb")
conn.set_client_encoding("UTF8")
cur = conn.cursor()
for name, cols in DDL.items():
    cur.execute(f"DROP TABLE IF EXISTS sicdb.{name}; CREATE TABLE sicdb.{name} ({cols});")
for name in ["cases", "d_references", "data_ref", "data_range", "medication", "unitlog"]:
    t = time.time()
    cur.execute(f"TRUNCATE sicdb.{name};")
    with gzip.open(rf"{SRC}\{name}.csv.gz", "rt", encoding="utf-8") as f:
        cur.copy_expert(f"COPY sicdb.{name} FROM STDIN WITH (FORMAT csv, HEADER true)", f)
    conn.commit()
    cur.execute(f"SELECT count(*) FROM sicdb.{name}")
    print(name, cur.fetchone()[0], f"{time.time() - t:.0f}s", flush=True)
cur.execute("CREATE INDEX IF NOT EXISTS medication_caseid ON sicdb.medication (caseid);"
            "CREATE INDEX IF NOT EXISTS data_range_caseid ON sicdb.data_range (caseid);")
conn.commit()
