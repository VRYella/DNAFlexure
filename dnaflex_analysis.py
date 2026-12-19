"""DNAflexure analysis core with descriptors.yaml v1.1.0 compatibility.

All profiles retain descriptor-specific physical units. No composite flexibility score
is calculated. Missing/ambiguous k-mers remain NaN.
"""
from __future__ import annotations
from pathlib import Path
import io, zipfile
import numpy as np
import pandas as pd
import yaml
from scipy import stats

ROOT = Path(__file__).resolve().parent
_RAW = yaml.safe_load((ROOT / "descriptors.yaml").read_text(encoding="utf-8"))

def _read_lookup_csv(path: Path, k: int) -> dict:
    if not path.exists():
        raise FileNotFoundError(
            f"External lookup table is missing: {path}. Restore the CSV listed in descriptors.yaml."
        )
    df = pd.read_csv(path)
    cols = {str(c).strip().lower(): c for c in df.columns}
    kcol = next((cols[x] for x in ("kmer","k-mer","sequence","word","mer","oligo") if x in cols), df.columns[0])
    vcol = next((cols[x] for x in ("value","score","mean","mgw","minor_groove_width","rise","cleavage","relative_rate") if x in cols and cols[x] != kcol), None)
    if vcol is None:
        numeric = [c for c in df.columns if c != kcol and pd.api.types.is_numeric_dtype(df[c])]
        if not numeric:
            raise ValueError(f"No numeric lookup-value column found in {path}.")
        vcol = numeric[0]
    table = {}
    for mer, val in zip(df[kcol], df[vcol]):
        mer = str(mer).strip().upper().replace("U","T")
        if len(mer) != k or set(mer) - set("ACGT"):
            continue
        if pd.isna(val):
            continue
        table[mer] = float(val)
    if not table:
        raise ValueError(f"No valid {k}-mer lookup rows found in {path}.")
    return table

def _normalise_registry(raw):
    """Accept v1.1.0 registry and the original compact registry."""
    entries = raw.get("descriptors", raw)
    normalized = {}
    for key, item in entries.items():
        if not isinstance(item, dict):
            continue
        meta = dict(item)
        meta["k"] = int(meta.get("kmer_size", meta.get("k", 0)))
        if meta["k"] < 1:
            raise ValueError(f"Descriptor {key!r} has no valid kmer_size/k.")
        meta["display_name"] = meta.get("display_name", key)
        meta["category"] = meta.get("category", "Unclassified")
        meta["deformation_mode"] = meta.get("deformation_mode", "Bending")
        meta["units"] = meta.get("units", "unspecified")
        meta["direction"] = meta.get("direction_convention", meta.get("direction", "not specified"))
        meta["status"] = meta.get("provenance_status", meta.get("status", "unverified"))
        meta["source"] = meta.get("source_citation", meta.get("source", "Not specified"))
        meta["doi"] = meta.get("doi")
        meta["interpretation"] = meta.get("interpretation", "Not specified.")
        meta["limitation"] = meta.get("limitations", meta.get("limitation", "Not specified."))
        if "values" in meta and isinstance(meta["values"], dict):
            table = {str(k).upper(): float(v) for k,v in meta["values"].items() if v is not None}
        elif meta.get("lookup_file"):
            # Lazy-load external tables so the application can start even when
            # optional higher-order tables have not been bundled by the user.
            table = {}
        else:
            table = {}
        meta["values"] = table
        normalized[key] = meta
    if not normalized:
        raise ValueError("No descriptors were found in descriptors.yaml.")
    return normalized

REGISTRY = _normalise_registry(_RAW)
DEFORMATION_MODES = ("Bending", "Twisting", "Stretching")
MODE_DESCRIPTORS = {
    mode: [key for key, meta in REGISTRY.items() if meta["deformation_mode"] == mode]
    for mode in DEFORMATION_MODES
}

def parse_sequences(text: str):
    if not text or not text.strip():
        raise ValueError("No sequence text was supplied.")
    lines=[x.strip() for x in text.replace("\r","").split("\n") if x.strip()]
    records=[]
    if any(x.startswith(">") for x in lines):
        name=None; chunks=[]
        for line in lines:
            if line.startswith(">"):
                if name is not None and chunks:
                    records.append((name, "".join(chunks).upper().replace("U","T")))
                name=line[1:].strip() or f"Sequence_{len(records)+1}"
                chunks=[]
            else:
                if name is None: raise ValueError("Sequence text before the first FASTA header.")
                chunks.append("".join(line.split()))
        if name is not None and chunks: records.append((name, "".join(chunks).upper().replace("U","T")))
    else:
        seq="".join("".join(lines).split()).upper().replace("U","T")
        records=[("Sequence_1",seq)]
    allowed=set("ACGTNRYKMSWBDHV")
    for name,seq in records:
        if not seq: raise ValueError(f"{name}: empty sequence.")
        bad=sorted(set(seq)-allowed)
        if bad: raise ValueError(f"{name}: unsupported symbols: {', '.join(bad)}")
        if not set(seq)&set("ACGT"): raise ValueError(f"{name}: no unambiguous A/C/G/T bases.")
    return records

def _descriptor_values(descriptor, registry=REGISTRY):
    meta=registry[descriptor]
    table=meta.get("values", {})
    if not table and meta.get("lookup_file"):
        lookup_path=(ROOT / str(meta["lookup_file"])).resolve()
        table=_read_lookup_csv(lookup_path, int(meta["k"]))
        meta["values"]=table
    if not table:
        raise FileNotFoundError(f"No lookup values are loaded for {descriptor}. Check its lookup_file in descriptors.yaml.")
    return table

def profile_sequence(sequence, descriptor, registry=REGISTRY):
    meta=registry[descriptor]; k=int(meta["k"]); seq=sequence.upper().replace("U","T")
    if len(seq)<k: raise ValueError(f"Sequence length {len(seq)} is shorter than {descriptor} k-mer size {k}.")
    table=_descriptor_values(descriptor, registry)
    # Encode each nucleotide as 2 bits and each overlapping k-mer as a base-4
    # integer. This avoids a Python-level loop over every k-mer and scales to
    # chromosome-sized sequences while preserving NaN for ambiguous/missing kmers.
    raw=np.frombuffer(seq.encode("ascii"),dtype=np.uint8)
    nt_lut=np.full(256,255,dtype=np.uint8)
    nt_lut[ord("A")]=0; nt_lut[ord("C")]=1
    nt_lut[ord("G")]=2; nt_lut[ord("T")]=3
    nt=nt_lut[raw]
    n=len(seq)-k+1
    codes=np.zeros(n,dtype=np.uint32)
    valid=np.ones(n,dtype=bool)
    for offset in range(k):
        part=nt[offset:offset+n]
        valid &= part < 4
        codes=(codes << 2) | np.where(part < 4,part,0).astype(np.uint32)
    lookup=np.full(1 << (2*k),np.nan,dtype=float)
    for mer,value in table.items():
        if len(mer)==k and not (set(mer)-set("ACGT")):
            code=0
            for base in mer:
                code=(code << 2) | {"A":0,"C":1,"G":2,"T":3}[base]
            lookup[code]=float(value)
    vals=lookup[codes]
    vals[~valid]=np.nan
    pos=np.arange(n,dtype=float)+1+(k-1)/2
    return pos,vals

def profile_dataset(records, descriptors=None):
    descriptors=descriptors or list(REGISTRY)
    return {name:{d:profile_sequence(seq,d) for d in descriptors if len(seq)>=REGISTRY[d]["k"]}
            for name,seq in records}

def bh_adjust(pvalues):
    p=np.asarray(pvalues,dtype=float); q=np.full(p.shape,np.nan); ok=np.isfinite(p)
    if not ok.any(): return q
    idx=np.flatnonzero(ok); order=np.argsort(p[ok]); ranked=p[ok][order]
    adj=ranked*len(ranked)/np.arange(1,len(ranked)+1)
    adj=np.minimum.accumulate(adj[::-1])[::-1]
    q[idx[order]]=np.clip(adj,0,1)
    return q

def hedges_g(a,b):
    a=np.asarray(a,float); b=np.asarray(b,float); a=a[np.isfinite(a)]; b=b[np.isfinite(b)]
    if len(a)<2 or len(b)<2: return np.nan
    df=len(a)+len(b)-2
    pooled=np.sqrt(((len(a)-1)*np.var(a,ddof=1)+(len(b)-1)*np.var(b,ddof=1))/df)
    if pooled==0: return 0.0 if np.mean(a)==np.mean(b) else np.inf
    return float((1-3/(4*df-1))*(np.mean(b)-np.mean(a))/pooled)

def _summary(x):
    x=np.asarray(x,float); x=x[np.isfinite(x)]; n=len(x)
    if not n: return dict(n=0,mean=np.nan,sd=np.nan,median=np.nan,q1=np.nan,q3=np.nan,ci_low=np.nan,ci_high=np.nan)
    mean=float(np.mean(x)); sd=float(np.std(x,ddof=1)) if n>1 else np.nan
    if n>1:
        half=stats.t.ppf(.975,n-1)*stats.sem(x); lo,hi=mean-half,mean+half
    else: lo=hi=np.nan
    q1,q3=np.quantile(x,[.25,.75])
    return dict(n=n,mean=mean,sd=sd,median=float(np.median(x)),q1=float(q1),q3=float(q3),ci_low=lo,ci_high=hi)

def sequence_level_table(records, descriptors=None):
    descriptors=descriptors or list(REGISTRY); rows=[]
    for name,seq in records:
        for d in descriptors:
            if len(seq)<REGISTRY[d]["k"]: continue
            _,v=profile_sequence(seq,d); s=_summary(v)
            rows.append({"Sequence":name,"Length_nt":len(seq),"Descriptor":d,"Mean":s["mean"],"SD":s["sd"],
                "Median":s["median"],"Q1":s["q1"],"Q3":s["q3"],"Resolved_kmers":s["n"],"Missing_kmers":len(v)-s["n"]})
    return pd.DataFrame(rows)

def welch_mean_difference_ci(a,b,confidence=.95):
    a=np.asarray(a,float); b=np.asarray(b,float); a=a[np.isfinite(a)]; b=b[np.isfinite(b)]
    if len(a)<2 or len(b)<2: return np.nan,np.nan,np.nan
    va,vb=np.var(a,ddof=1),np.var(b,ddof=1); se2=va/len(a)+vb/len(b); diff=float(np.mean(b)-np.mean(a))
    if se2==0: return diff,np.nan,np.nan
    den=(va/len(a))**2/(len(a)-1)+(vb/len(b))**2/(len(b)-1)
    df=se2**2/den if den>0 else np.inf; half=stats.t.ppf((1+confidence)/2,df)*np.sqrt(se2)
    return diff,diff-half,diff+half

def group_summary_tests(records,groups,descriptors=None):
    descriptors=descriptors or list(REGISTRY); table=sequence_level_table(records,descriptors)
    if table.empty: return table,pd.DataFrame()
    table["Group"]=[groups[n] for n in table["Sequence"]]; group_names=list(dict.fromkeys(table["Group"])); rows=[]
    for d in descriptors:
        sub=table[table.Descriptor==d]; vals=[sub.loc[sub.Group==g,"Mean"].dropna().to_numpy() for g in group_names]
        if sum(bool(len(v)) for v in vals)<2: continue
        if len(group_names)==2:
            a,b=vals; nz=len(a)>1 and len(b)>1 and (np.var(a,ddof=1)>0 or np.var(b,ddof=1)>0)
            welch=stats.ttest_ind(a,b,equal_var=False) if nz else None
            mw=stats.mannwhitneyu(a,b,alternative="two-sided",method="auto") if len(a) and len(b) else None
            diff,lo,hi=welch_mean_difference_ci(a,b)
            row={"Descriptor":d,"Test":"Welch t-test / Mann–Whitney U","Group_A":group_names[0],"n_A":len(a),
                 "Mean_A":np.mean(a) if len(a) else np.nan,"Group_B":group_names[1],"n_B":len(b),
                 "Mean_B":np.mean(b) if len(b) else np.nan,"Mean_difference_B_minus_A":diff,
                 "Difference_CI95_low":lo,"Difference_CI95_high":hi,"Hedges_g_B_minus_A":hedges_g(a,b),
                 "Welch_p":welch.pvalue if welch else np.nan,"Mann_Whitney_p":mw.pvalue if mw else np.nan}
        else:
            valid=[v for v in vals if len(v)>=1]; kw=stats.kruskal(*valid) if len(valid)>=2 else None
            row={"Descriptor":d,"Test":"Kruskal–Wallis (exploratory)","Kruskal_Wallis_p":kw.pvalue if kw else np.nan}
        rows.append(row)
    result=pd.DataFrame(rows)
    for col in [c for c in result.columns if c.endswith("_p")]:
        result[col.replace("_p","_q_BH")]=bh_adjust(result[col].to_numpy())
    return table,result

def positional_two_group(records_a,records_b,descriptor):
    if not records_a or not records_b: raise ValueError("Both groups need at least one sequence.")
    lengths={len(s) for _,s in records_a+records_b}
    if len(lengths)!=1: raise ValueError("All sequences must have equal length and aligned coordinates.")
    pos,_=profile_sequence(records_a[0][1],descriptor)
    a=np.vstack([profile_sequence(s,descriptor)[1] for _,s in records_a])
    b=np.vstack([profile_sequence(s,descriptor)[1] for _,s in records_b]); rows=[]
    for j,x in enumerate(pos):
        av=a[:,j]; av=av[np.isfinite(av)]; bv=b[:,j]; bv=bv[np.isfinite(bv)]
        sa,sb=_summary(av),_summary(bv); nz=len(av)>=2 and len(bv)>=2 and (np.var(av,ddof=1)>0 or np.var(bv,ddof=1)>0)
        test=stats.ttest_ind(av,bv,equal_var=False) if nz else None
        diff,lo,hi=welch_mean_difference_ci(av,bv)
        rows.append({"Position_nt":x,"n_A":len(av),"Mean_A":sa["mean"],"SD_A":sa["sd"],"n_B":len(bv),
            "Mean_B":sb["mean"],"SD_B":sb["sd"],"Difference_B_minus_A":diff,"Difference_CI95_low":lo,
            "Difference_CI95_high":hi,"Welch_p":test.pvalue if test else np.nan})
    df=pd.DataFrame(rows); df["Welch_q_BH"]=bh_adjust(df.Welch_p); return df,a,b

def sliding_window_profiles(records,descriptor,window_nt=10,step_nt=1):
    if window_nt<1 or step_nt<1: raise ValueError("Window and step must be positive integers.")
    if not records: raise ValueError("At least one sequence is required.")
    lengths={len(s) for _,s in records}
    if len(lengths)!=1: raise ValueError("Sliding-window comparison requires equal-length sequences.")
    length=next(iter(lengths))
    if window_nt>length: raise ValueError("Window size cannot exceed sequence length.")
    starts=np.arange(1,length-window_nt+2,step_nt,dtype=int); ends=starts+window_nt-1
    mid=(starts+ends)/2; result=[]
    for name,seq in records:
        pos,values=profile_sequence(seq,descriptor); valid=np.isfinite(values)
        csum=np.r_[0.,np.cumsum(np.where(valid,values,0.))]; ccount=np.r_[0,np.cumsum(valid.astype(int))]
        left=np.searchsorted(pos,starts,"left"); right=np.searchsorted(pos,ends,"right")
        sums=csum[right]-csum[left]; counts=ccount[right]-ccount[left]
        means=np.divide(sums,counts,out=np.full(len(starts),np.nan),where=counts>0)
        for j,(a,b) in enumerate(zip(left,right)):
            v=values[a:b]; v=v[np.isfinite(v)]
            result.append({"Sequence":name,"Descriptor":descriptor,"Window_start_nt":int(starts[j]),
                "Window_end_nt":int(ends[j]),"Window_midpoint_nt":float(mid[j]),"Mean_property":float(means[j]),
                "SD_within_window":float(np.std(v,ddof=1)) if len(v)>1 else np.nan,"Resolved_steps":int(counts[j])})
    return pd.DataFrame(result)

def make_analysis_zip(csv_tables,figures):
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,"w",zipfile.ZIP_DEFLATED) as z:
        for name,df in csv_tables.items(): z.writestr(name,df.to_csv(index=False))
        for name,data in figures.items(): z.writestr(name,data)
    return buf.getvalue()
