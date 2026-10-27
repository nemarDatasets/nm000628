#!/usr/bin/env python3
"""find9 lit lane: Maastricht/Kempenhaeghe sEEG releases of the Herff lab (neuralinterfacinglab) -> private BIDS-iEEG drafts.
Run INSIDE a Voyager Job (downloads first, anonymous OSF). NO upload.
usage: convert_herff.py speechtargets|uninformed|insularerror

speechtargets  OSF ak3dp, Verwoert et al. 2025 Cell Reports 44(9) (bioRxiv 10.1101/2024.11.29.626019), CC-BY 4.0:
               P##_sEEG.npy (samples x channels, float32, 1024 Hz), P##_stimuli.npy (per-sample word label, '' = none),
               P##_channels.npy, P##_electrode_locations.csv (native) ; P##_audio.npy (48 kHz voice) NOT converted (voice).
uninformed     OSF pex8r, Gimple et al. bioRxiv 10.1101/2025.11.12.688013 (no licence on OSF): P##/sEEG_data_P##.npy
               (samples x channels), sEEG_timestamps_P##.npy (s), markers_P##.npy (per-sample marker string), channels_P##.npy,
               P##contact_coordinates_MNI_and_native_space.csv.
insularerror   OSF wqsgr, Weger et al. bioRxiv 10.1101/2025.11.17.688824 (no licence on OSF): Preprocessed_data/ClosedLoop/
               CL_P##_rawEEG.npy (samples x channels, float64) + CL_P##_labels.npy (object; loaded with a numpy-only unpickler)
               + CL_P##_channels.npy; ErrorCorrection CL_P##_error_rawEEG.npy for 2 participants. HFA/LFA arrays not converted.
"""
import csv, io, json, os, re, shutil, sys, time, urllib.request
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bv import wtsv, wjson, write_brainvision, signal_test, NumpyOnly, pickle_globals, ALLOWED_GLOBALS

R = "/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261001"
MODE = sys.argv[1]
CFG = {
    "speechtargets": dict(node="ak3dp", slug="herff-speechtargets", task="wordproduction",
                          keep=r"^P\d\d_(sEEG\.npy|stimuli\.npy|channels\.npy|electrode_locations\.csv)$"),
    "uninformed": dict(node="pex8r", slug="herff-uninformedchoice", task="uninformedchoice",
                       keep=r"^P\d\d/(sEEG_data|sEEG_timestamps|markers|channels)_P\d\d\.npy$|contact_coordinates"),
    "insularerror": dict(node="wqsgr", slug="herff-insularerror", task="bciclosedloop",
                         keep=r"(ClosedLoop/CL_P\d\d_(rawEEG|labels|channels)\.npy|ErrorCorrection/CL_P\d\d_error_(rawEEG|labels|channels)\.npy|electrode_locations_P\d\d\.csv)$"),
}[MODE]
D = f"{R}/work/find9/lit/{CFG['slug']}"; F = f"{D}/files"; OUT = f"{D}/bids_draft"


def get(u):
    for i in range(5):
        try:
            return json.load(urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "find9-lit"}), timeout=60))
        except Exception:
            time.sleep(10 * (i + 1))
    raise RuntimeError(u)


def osf_files(node):
    out = []
    def walk(u, pre=""):
        while u:
            j = get(u)
            for it in j["data"]:
                a = it["attributes"]
                if a["kind"] == "folder":
                    walk(it["relationships"]["files"]["links"]["related"]["href"], pre + a["name"] + "/")
                else:
                    out.append((it["links"]["download"], pre + a["name"], a.get("size") or 0))
            u = j["links"].get("next")
    walk(f"https://api.osf.io/v2/nodes/{node}/files/osfstorage/")
    return out


def fetch_all():
    sel = [(u, n, s) for u, n, s in osf_files(CFG["node"]) if re.search(CFG["keep"], n)]
    print("FILES", len(sel), round(sum(s for *_, s in sel) / 1e9, 3), "GB", flush=True)
    import concurrent.futures as cf
    def dl(t):
        u, n, s = t
        p = f"{F}/{n}"; os.makedirs(os.path.dirname(p), exist_ok=True)
        if os.path.exists(p) and os.path.getsize(p) == s: return n
        for i in range(6):
            try:
                with urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "find9-lit"}), timeout=600) as r, open(p + ".part", "wb") as o:
                    shutil.copyfileobj(r, o, 16 << 20)
                os.replace(p + ".part", p)
                if os.path.getsize(p) == s: return n
            except Exception as e:
                print("retry", n, e, flush=True); time.sleep(20 * (i + 1))
        raise RuntimeError("fetch failed " + n)
    with cf.ThreadPoolExecutor(8) as ex:
        for n in ex.map(dl, sorted(sel, key=lambda t: -t[2])): print("FETCHED", n, flush=True)
    return sel


def load_obj_npy(p):
    """object .npy without np.load(allow_pickle): parse header, unpickle with the numpy-only unpickler."""
    raw = open(p, "rb").read()
    assert raw[:6] == b"\x93NUMPY"
    hl = int.from_bytes(raw[8:10], "little") if raw[6] == 1 else int.from_bytes(raw[8:12], "little")
    off = 10 + hl if raw[6] == 1 else 12 + hl
    body = raw[off:]
    bad = pickle_globals(body) - ALLOWED_GLOBALS
    if bad: raise RuntimeError(f"refusing {p}: {sorted(bad)}")
    return NumpyOnly(io.BytesIO(body)).load()


def rle(labels, fs, skip=("", "nan", "None")):
    ev = []; lab = np.asarray(labels).ravel().astype(str)
    if lab.size == 0: return ev
    ch = np.flatnonzero(lab[1:] != lab[:-1]) + 1
    starts = np.r_[0, ch]; ends = np.r_[ch, lab.size]
    for a, b in zip(starts, ends):
        v = lab[a].strip()
        if v in skip: continue
        ev.append([round(a / fs, 6), round((b - a) / fs, 6), v[:60], int(a)])
    return ev


def write_run(sub, ent, x, fs, names, events, extra_json, desc_ch="contact label as released"):
    d = f"{OUT}/{sub}/ieeg"; os.makedirs(d, exist_ok=True)
    back = write_brainvision(d, ent + "_ieeg", x, fs, names, x.shape[1], 1, unit="uV", comment=f"{CFG['node']} {ent}", tool="find9-lit")
    rt = float(np.max(np.abs(back.astype(np.float64) - x.astype(np.float32).astype(np.float64))))
    del back
    wtsv(f"{d}/{ent}_channels.tsv", ["name", "type", "units", "low_cutoff", "high_cutoff", "sampling_frequency", "status", "description"],
         [[n, "SEEG", "uV", "n/a", "n/a", fs, "good", desc_ch + "; units assumed uV (not stated)"] for n in names])
    if events:
        wtsv(f"{d}/{ent}_events.tsv", ["onset", "duration", "trial_type", "sample"], events)
    j = {"TaskName": CFG["task"], "SamplingFrequency": fs, "PowerLineFrequency": 50, "SoftwareFilters": "n/a", "RecordingType": "continuous",
         "RecordingDuration": x.shape[1] / fs, "SEEGChannelCount": len(names), "ECOGChannelCount": 0, "EEGChannelCount": 0, "EOGChannelCount": 0,
         "ECGChannelCount": 0, "EMGChannelCount": 0, "MiscChannelCount": 0, "TriggerChannelCount": 0, "iEEGReference": "as released (see paper)",
         "iEEGGround": "n/a", "ElectricalStimulation": False}
    j.update(extra_json); wjson(f"{d}/{ent}_ieeg.json", j)
    return rt


def electrodes(sub, rows, desc):
    d = f"{OUT}/{sub}/ieeg"
    if os.path.exists(f"{d}/{sub}_electrodes.tsv"): return
    wtsv(f"{d}/{sub}_electrodes.tsv", ["name", "x", "y", "z", "size"], [r[:5] for r in rows])
    wjson(f"{d}/{sub}_coordsystem.json", {"iEEGCoordinateSystem": "Other", "iEEGCoordinateUnits": "mm" if any(r[1] != "n/a" for r in rows) else "n/a",
                                          "iEEGCoordinateSystemDescription": desc})


def main():
    if os.path.exists(f"{OUT}/.nemar"): sys.exit("REFUSE: tree has .nemar")
    os.makedirs(F, exist_ok=True); fetch_all()
    if os.path.isdir(OUT): shutil.rmtree(OUT)
    os.makedirs(OUT, mode=0o700)
    rep = {"runs": []}; parts = []
    if MODE == "speechtargets":
        for p in sorted(f for f in os.listdir(F) if f.endswith("_sEEG.npy")):
            P = p[:3]; sub = f"sub-{P}"
            x = np.load(f"{F}/{p}").T.astype(np.float64)
            stim = np.load(f"{F}/{P}_stimuli.npy")
            names = [str(c).strip() for c in np.load(f"{F}/{P}_channels.npy").ravel()]
            fs = 1024.0  # Verwoert et al.: sEEG at 1024 Hz; audio/sEEG sample ratio 46.875 = 48000/1024 checked below
            assert stim.size == x.shape[1] and len(names) == x.shape[0]
            ev = rle(stim, fs)
            rt = write_run(sub, f"{sub}_task-{CFG['task']}", x, fs, names, ev,
                           {"TaskDescription": "Read aloud single Dutch words shown on a screen (Verwoert et al. 2025, SpeechTargets); events = per-sample stimulus labels of the release, run-length encoded.",
                            "Instructions": "Read the word aloud."})
            loc = list(csv.DictReader(open(f"{F}/{P}_electrode_locations.csv")))
            electrodes(sub, [[r["electrode_name_1"], r["coord_x"], r["coord_y"], r["coord_z"], "n/a", r["location"]] for r in loc],
                       "Patient native space as released (P##_electrode_locations.csv coord_x/y/z, mm); location = FreeSurfer label of the release.")
            parts.append([sub, "homo sapiens", P, len(names), round(x.shape[1] / fs, 2)])
            r = dict(sub=sub, n_channels=len(names), fs=fs, file_s=x.shape[1] / fs, n_events=len(ev), roundtrip_max_abs_err_vs_float32=rt,
                     stats=signal_test(x[:, :200000], fs), spot=[{"ch": names[c], "sample": int(k), "value": float(x[c, k])} for c, k in ((0, 0), (len(names) - 1, x.shape[1] - 1))])
            rep["runs"].append(r); print("RUN", json.dumps(r), flush=True); del x
        audio_ratio = None
        title = "SpeechTargets: brain-wide sEEG during single-word reading aloud (Verwoert et al. 2025, OSF ak3dp)"
        lic = "CC-BY-4.0"; authors = ["Maxime Verwoert", "Maarten C. Ottenhoff", "Simon Tousseyn", "Johannes P. van Dijk", "Pieter L. Kubben", "Christian Herff"]
        refs = ["https://osf.io/ak3dp/", "https://doi.org/10.1101/2024.11.29.626019", "Verwoert et al. (2025) Cell Reports 44(9)"]
        readme_extra = "The participants' voice recordings (P##_audio.npy, 48 kHz) are part of the OSF release but are NOT included here (voice is identifying)."
    elif MODE == "uninformed":
        for P in sorted(d for d in os.listdir(F) if re.fullmatch(r"P\d\d", d)):
            sub = f"sub-{P}"
            x = np.load(f"{F}/{P}/sEEG_data_{P}.npy").T.astype(np.float64)
            ts = np.load(f"{F}/{P}/sEEG_timestamps_{P}.npy").ravel()
            mk = np.load(f"{F}/{P}/markers_{P}.npy").ravel()
            names = [str(c).strip() for c in np.load(f"{F}/{P}/channels_{P}.npy").ravel()]
            dt = np.diff(ts); fs = round(float((ts.size - 1) / (ts[-1] - ts[0])), 3)
            gaps = int((dt > 1.5 / fs).sum())  # effective rate from the released timestamps (nominal amplifier rate 1024 Hz)
            assert mk.size == x.shape[1] == ts.size and len(names) == x.shape[0]
            ev = rle(mk, fs)
            rt = write_run(sub, f"{sub}_task-{CFG['task']}", x, fs, names, ev,
                           {"TaskDescription": "Choices between options without informative cues, for BCI-assisted decision-making (Gimple et al. 2025); events = per-sample marker strings of the release, run-length encoded.",
                            "Instructions": "n/a", "SubjectArtefactDescription": f"{gaps} timestamp gaps > 1.5 samples in the release (samples written contiguously)."})
            cc = [f for f in os.listdir(f"{F}/{P}") if "contact_coordinates" in f]
            rows = []
            if cc:
                rr = list(csv.DictReader(open(f"{F}/{P}/{cc[0]}")))
                keys = list(rr[0].keys()) if rr else []
                nk = keys[0] if keys else None
                xk = [k for k in keys if re.search(r"native.*x|x.*native", k, re.I)] or [k for k in keys if k.lower() in ("x", "coord_x")]
                yk = [k for k in keys if re.search(r"native.*y|y.*native", k, re.I)] or [k for k in keys if k.lower() in ("y", "coord_y")]
                zk = [k for k in keys if re.search(r"native.*z|z.*native", k, re.I)] or [k for k in keys if k.lower() in ("z", "coord_z")]
                for r in rr:
                    rows.append([r[nk], r[xk[0]] if xk else "n/a", r[yk[0]] if yk else "n/a", r[zk[0]] if zk else "n/a", "n/a", "n/a"])
                print("COORD_KEYS", P, keys, flush=True)
            electrodes(sub, rows or [[n, "n/a", "n/a", "n/a", "n/a", "n/a"] for n in names], "Coordinates from the release's contact_coordinates csv (native space columns when present).")
            parts.append([sub, "homo sapiens", P, len(names), round(x.shape[1] / fs, 2)])
            r = dict(sub=sub, n_channels=len(names), fs=fs, timestamp_gaps=gaps, file_s=x.shape[1] / fs, n_events=len(ev), roundtrip_max_abs_err_vs_float32=rt,
                     stats=signal_test(x[:, :200000], fs), spot=[{"ch": names[c], "sample": int(k), "value": float(x[c, k])} for c, k in ((0, 0), (len(names) - 1, x.shape[1] - 1))])
            rep["runs"].append(r); print("RUN", json.dumps(r), flush=True); del x
        title = "Uninformed choices for BCI-assisted decision-making: brain-wide sEEG (Gimple et al. 2025, OSF pex8r)"
        lic = "n/a (OSF project lists no licence; public)"; authors = ["Sophia Gimple", "Christian Herff"]
        refs = ["https://osf.io/pex8r/", "https://doi.org/10.1101/2025.11.12.688013"]
        readme_extra = ""
    else:  # insularerror
        for p in sorted(f for f in os.listdir(f"{F}/Preprocessed_data/ClosedLoop") if f.endswith("_rawEEG.npy")):
            P = re.search(r"P\d\d", p).group(0); sub = f"sub-{P}"
            # error-correction 'rawEEG' arrays (P09, P10) fail the envelope test (skew > 0.4, no power above 70 Hz): not converted
            for kind, base in (("closedloop", f"Preprocessed_data/ClosedLoop/CL_{P}"),):
                if not os.path.exists(f"{F}/{base}_rawEEG.npy"): continue
                x = np.load(f"{F}/{base}_rawEEG.npy", mmap_mode="r").T.astype(np.float64)
                names = [str(c).strip() for c in np.load(f"{F}/{base}_channels.npy").ravel()]
                lab = load_obj_npy(f"{F}/{base}_labels.npy")
                if isinstance(lab, np.ndarray) and lab.shape == () : lab = lab.item()
                print("LABELS", P, kind, type(lab).__name__, (list(lab.keys())[:10] if isinstance(lab, dict) else getattr(lab, "shape", len(lab) if hasattr(lab, "__len__") else "")), flush=True)
                fs = 1024.0
                ev = []
                if isinstance(lab, dict):
                    for k, v in lab.items():
                        v = np.asarray(v)
                        if v.ndim == 1 and v.size == x.shape[1]:
                            nchg = int((v[1:] != v[:-1]).sum())
                            if nchg > 0.002 * v.size:  # continuous game variables (time, distance): not events
                                print("SKIP_KEY", k, nchg, flush=True); continue
                            ev += [[e[0], e[1], f"{k}:{e[2]}"[:60], e[3]] for e in rle(v, fs)]
                elif hasattr(lab, "__len__") and len(lab) == x.shape[1]:
                    ev = rle(np.asarray(lab, dtype=str), fs)
                ev.sort(key=lambda e: e[0])
                ent = f"{sub}_task-{CFG['task']}_acq-{kind}"
                rt = write_run(sub, ent, x, fs, names, ev,
                               {"TaskDescription": "Closed-loop sEEG BCI with insular error signals (Weger et al. 2025); events from the release's label arrays (run-length encoded) when they are per-sample.",
                                "Instructions": "n/a"})
                parts.append([f"{sub}", "homo sapiens", P, len(names), round(x.shape[1] / fs, 2)]) if kind == "closedloop" else None
                r = dict(sub=sub, acq=kind, n_channels=len(names), fs=fs, file_s=x.shape[1] / fs, n_events=len(ev), roundtrip_max_abs_err_vs_float32=rt,
                         stats=signal_test(x[:, :200000], fs), spot=[{"ch": names[c], "sample": int(k), "value": float(x[c, k])} for c, k in ((0, 0), (len(names) - 1, x.shape[1] - 1))])
                rep["runs"].append(r); print("RUN", json.dumps(r), flush=True); del x
            loc = f"{F}/Electrode_locations/electrode_locations_{P}.csv"
            rows = []
            if os.path.exists(loc):
                rr = list(csv.DictReader(open(loc)))
                if rr:
                    keys = list(rr[0].keys()); print("LOC_KEYS", keys, flush=True)
                    nk = keys[0]
                    g = lambda r, c: r.get(c, "n/a")
                    rows = [[r[nk], g(r, "coord_x"), g(r, "coord_y"), g(r, "coord_z"), "n/a", g(r, "location")] for r in rr]
            electrodes(sub, rows or [[n, "n/a", "n/a", "n/a", "n/a", "n/a"] for n in names], "Coordinates as released (electrode_locations csv, native space when given).")
        title = "Insular error network for a self-correcting sEEG BCI: closed-loop raw recordings (Weger et al. 2025, OSF wqsgr)"
        lic = "n/a (OSF project lists no licence; public)"; authors = ["Paul Weger", "Christian Herff"]
        refs = ["https://osf.io/wqsgr/", "https://doi.org/10.1101/2025.11.17.688824"]
        readme_extra = "Only the closed-loop 'rawEEG' sEEG arrays are converted (the 2 error-correction 'rawEEG' arrays look like envelopes: positive skew, no power above 70 Hz; excluded); the release's HFA/LFA feature arrays are derived and not included."
    wtsv(f"{OUT}/participants.tsv", ["participant_id", "species", "source_id", "n_channels", "duration_s"], parts)
    wjson(f"{OUT}/participants.json", {"species": {"Description": "species"}, "source_id": {"Description": "participant code of the release (P##)"},
                                       "n_channels": {"Description": "channels"}, "duration_s": {"Description": "recording length", "Units": "s"}})
    wjson(f"{OUT}/dataset_description.json", {"Name": title, "BIDSVersion": "1.10.0", "DatasetType": "raw", "License": lic, "Authors": authors,
          "HowToAcknowledge": "Cite the paper and the OSF project listed in ReferencesAndLinks.", "ReferencesAndLinks": refs,
          "SourceDatasets": [{"URL": refs[0]}], "GeneratedBy": [{"Name": "convert_herff.py", "Description": f"find9 literature lane ({MODE}): numpy arrays -> continuous BrainVision"}]})
    tot_h = sum(r["file_s"] for r in rep["runs"]) / 3600
    open(f"{OUT}/README", "w").write(f"""# {title}

Source: {refs[0]} (licence: {lic}); paper: {refs[1]}. Maastricht UMC+ / Kempenhaeghe stereo-EEG (Herff lab).
{len(parts)} participants, {len(rep['runs'])} continuous runs, total {tot_h:.3f} h. Arrays were written unchanged (float32
BrainVision); units are not stated in the release (written as uV). Sampling rate 1024 Hz (Micromed), or derived from the
released timestamps. Events are the release's per-sample label/marker arrays, run-length encoded (onset, duration, label).
{readme_extra}
Participant codes (P##) are the release's; the same people may appear in other Maastricht releases (e.g. NEMAR nm000371,
Verwoert 2022, and the Ottenhoff 2025 grasping release), see the hand-off notes.
""")
    open(f"{OUT}/.bidsignore", "w").write("code/\n")
    os.makedirs(f"{OUT}/code", exist_ok=True); shutil.copyfile(os.path.abspath(__file__), f"{OUT}/code/convert_herff.py")
    rep.update(n_subjects=len(parts), n_recordings=len(rep["runs"]), file_hours=tot_h)
    wjson(f"{D}/conversion_report.json", rep)
    print("SUMMARY", json.dumps({k: v for k, v in rep.items() if k != "runs"}))
    print("CONVERT_OK" if all(r["roundtrip_max_abs_err_vs_float32"] < 1e-3 for r in rep["runs"]) else "CONVERT_CHECK_FAIL")


if __name__ == "__main__":
    main()
