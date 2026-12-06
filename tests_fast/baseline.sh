#!/bin/bash
# Reference values of the unmodified PyORBIT 12 for the test configurations (run on a compute node).
#     tests_fast/baseline.sh
. /work2/lbuc/jzhao/PyORBIT_v12_fast/tests_fast/env.sh
mkdir -p $DEV/out $DEV/.mpl
echo "reference pyorbit: $(REF -c 'import pyorbit, os; print(pyorbit.__version__, os.path.dirname(pyorbit.__file__))' 2>/dev/null | tail -1)"
echo "new pyorbit:       $(NEW -c 'import pyorbit, os; print(pyorbit.__version__, os.path.dirname(pyorbit.__file__))' 2>/dev/null | tail -1)"
for c in ${CONFIGS:-nogp2p gp2p gp3p}; do
    REF $TREE/tests_fast/lnprob_dump.py $DEV/cfg/$c.yaml $DEV/out/ref_$c --n ${N:-300} --time 2>&1 | grep -a '^{' | tail -1
done
