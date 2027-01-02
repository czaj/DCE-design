"""Invalid specifications: the same identifier and the same message as MATLAB."""
import numpy as np
import pytest

import reference as ref
import dcedesign
from dcedesign import DceError

pytestmark = pytest.mark.skipif(not ref.have_reference(), reason="tests/reference is missing: run dce_dev_reference in MATLAB")

# MATLAB's message quotes the text of MATLAB's own parser or names MATLAB types: only the identifier is compared
MESSAGE_DIFFERS = {
    "constraint_syntax", "constraint_assignment", "constraint_short_circuit", "constraint_unbalanced",
}

CASES = ref.corpus()["errors"] if ref.have_reference() else []


@pytest.mark.parametrize("e", CASES, ids=[e["id"] for e in CASES])
def test_error(e):
    want = ref.errors()[e["id"]]
    assert want["identifier"], "MATLAB raised no error for this case"
    with pytest.raises(DceError) as got:
        if e["call"] == "check":
            dcedesign.check(e["spec"])
        else:
            kw = {"Blocks": e["blocks"]} if "blocks" in e else {}
            dcedesign.evaluate(e["spec"], np.asarray(e["design"], dtype=float), Verbose=0, **kw)
    assert got.value.identifier == want["identifier"], got.value.message
    if e["id"] not in MESSAGE_DIFFERS:
        assert got.value.message == want["message"]
