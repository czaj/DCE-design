"""Write specs.json: the evaluations of panel models in tests/reference/cases and tests/reference/p1 whose repetitions need MATLAB's draws.

Every one of them was made with Sobol draws, which Python cannot reproduce. refM7c in dce_dev_reference.m reads the
list and writes the draws that dd_evalnoise used (seeds Seed + k * 1000003) to draws.json. The draws depend on the
compiled specification, the number of rows and the options, not on the levels: designs that share these share a record.

    python make_specs.py
"""
import glob
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.dirname(HERE)


def main() -> None:
    out = []
    for folder in ("cases", "p1"):
        for file in sorted(glob.glob(os.path.join(REF, folder, "*.json"))):
            with open(file, encoding="utf-8") as f:
                c = json.load(f)
            cid = os.path.splitext(os.path.basename(file))[0]
            seen = set()
            for d in c.get("designs") or []:
                for z in (d, d.get("also")):
                    if not isinstance(z, dict) or "result" not in z:
                        continue
                    if not any(isinstance(q["panelIntegration"], dict) and q["panelIntegration"]["repetitions"] for q in z["result"]["models"]):
                        continue
                    options = z.get("options", z.get("evaluate", c.get("evaluate") or {}))
                    rows = d["values"]["size"][0]
                    key = json.dumps([rows, d["blocks"]["size"][0] > 0, options], sort_keys=True)
                    if key in seen or str(options.get("DrawType", "")).lower() == "halton":
                        continue
                    seen.add(key)
                    out.append({"folder": folder, "id": cid, "also": z is not d, "rows": rows, "blocked": d["blocks"]["size"][0] > 0,
                                "spec": c["spec"], "values": d["values"], "blocks": d["blocks"], "options": options,
                                "seed": z["result"]["seed"]})
    with open(os.path.join(HERE, "specs.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump({"evaluations": out}, f, ensure_ascii=False)
        f.write("\n")
    print("%d evaluations" % len(out))


if __name__ == "__main__":
    main()
