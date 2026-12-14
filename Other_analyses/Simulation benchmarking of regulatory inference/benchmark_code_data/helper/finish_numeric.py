"""Run the final independent archive audit, pair-table rescoring and report preparation."""
from pathlib import Path
import json,subprocess,sys
import audit_final,prepare_report

audit_final.main()
rescored=subprocess.run([sys.executable,'/helper/rescore_tables.py','/deliver'],
    capture_output=True,text=True,check=True)
record=json.loads(rescored.stdout)
assert record['pass_all']
Path('/deliver/reproducibility/PAIR_TABLE_RESCORING_VERIFIED.json').write_text(json.dumps(record,indent=2))
print(rescored.stdout,flush=True)
prepare_report.main()
print('ALL_NUMERIC_AUDITS_AND_REPORT_INPUTS_COMPLETED',flush=True)
