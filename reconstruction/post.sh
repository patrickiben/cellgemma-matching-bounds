#!/bin/bash
set -euo pipefail
X=$1;K=$(cd "$(dirname "$0")" && pwd);part=$2
py="$X/tools/env/bin/python";w="$X/compute";s="$X/sources/src5"
label=primary;data="$w/data"
if test "$part" = view;then label=additional;data="$w/data/filtered";fi
while ! test -s "$X/log/$label.exit";do sleep 5;done
"$py" -c 'import json,sys;assert json.load(open(sys.argv[1]))["exit"]==0' "$X/log/$label.exit"
if test "$part" = main;then
 "$py" -B "$K/stage.py" "$X" src5 local.py cohort.py fetch.py blocks.py partition.py rules.py world.py experiment.py ple.py analysis.py sensitivity.py certify.py tracked.py geometry.py audit.py measure.py exact.py verify_witness.py rankcheck.py prepare.py reference.R reader.R transition_check.py
fi
function execute_step() {
 local name=$1;shift
 /bin/bash "$K/exec.sh" "$X" "$name" -- "$@"
}
for job in fit shock cert;do execute_step "$job$part" "$py" -Bu "$s/tracked.py" "$job" "$part";done
execute_step "distance$part" "$py" -Bu "$s/transition_check.py" "$data" "$w/study" "$w/study/$part/decisions.csv" "$w/study/$part/distance.json"
execute_step "reader$part" /usr/local/bin/Rscript --vanilla "$s/reader.R" "$w/data" "$w/study" "$part"
if test "$part" = main;then
 execute_step auditInput "$py" -Bu "$s/prepare.py"
 execute_step audits "$py" -Bu "$s/exact.py" "$w/audit_inputs" "$w/calculation" "$w/audit_manifest.json"
 execute_step duals "$py" -Bu "$s/verify_witness.py" "$w/audit_inputs" "$w/calculation" "$w/audit_manifest.json"
 execute_step complementary "$py" -Bu "$s/audit.py" "$w/study" "$w/crt" "$w/audit"
 execute_step calibrate /usr/local/bin/Rscript --vanilla "$s/reference.R" "$w/audit/reference.csv" "$w/partial.csv"
 execute_step tables "$py" -Bu "$s/rankcheck.py"
fi
