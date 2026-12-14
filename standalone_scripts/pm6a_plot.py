#!/usr/bin/env python3
"""
pm6a_plot.py — Standalone visualization script for plantm6a outputs.

USAGE
    python pm6a_plot.py stats  --input a.tsv [b.tsv ...] --labels AT Rice --output-dir figs/
    python pm6a_plot.py motif  --input a.tsv [b.tsv ...] --labels AT Rice --output-dir figs/ [--mode simple|complete]
    python pm6a_plot.py annotate  --input sites_annotated.tsv --output-dir figs/ [--species-name Arabidopsis]
    python pm6a_plot.py conservation  --summary-dir conservation_summary/ --output-dir figs/

INPUTS
    stats:        plantm6a stats TSV (key-value table, one file per sample)
    motif:        plantm6a motif TSV (key-value table, one file per sample)
    annotate:     plantm6a annotate-sites TSV (per-site table with region + gene_biotype cols)
    conservation: directory from plantm6a summarize-conservation (pair_summary.tsv + pair_region_breakdown.tsv)

OUTPUTS
    stats:        region_distribution.[svg/pdf/png], modification_rate.[svg/pdf/png]
    motif:        motif_distribution.[svg/pdf/png], motif_strand.[svg/pdf/png]
    annotate:     region_distribution.[svg/pdf/png], region_bar.[svg/pdf/png], biotype_distribution.[svg/pdf/png]
    conservation: conservation_summary.[svg/pdf/png], conservation_region.[svg/pdf/png]

PYTHON DEPENDENCIES
    matplotlib >= 3.5, numpy >= 1.21, pandas >= 1.3

EXTERNAL TOOL DEPENDENCIES
    none
"""

import argparse
import sys
from pathlib import Path
import numpy as np

# ── COPIED FROM plantm6a ─────────────────────────────────────────────────────

REGION_COLORS = {
    "5utr":        "#F4A261",
    "cds":         "#2A9D8F",
    "3utr":        "#E9C46A",
    "lncrna_exon": "#9B72CF",
    "noncoding":   "#A8DADC",
    "intron":      "#8D99AE",
    "intergenic":  "#CED4DA",
}
REGION_ORDER = ["cds", "3utr", "5utr", "lncrna_exon", "intron", "noncoding", "intergenic"]
REGION_KEYS_FALLBACK = [
    ("5utr",        ["5utr_m6A_sites",   "5utr_modification_sites"]),
    ("cds",         ["cds_m6A_sites",    "cds_modification_sites"]),
    ("3utr",        ["3utr_m6A_sites",   "3utr_modification_sites"]),
    ("lncrna_exon", ["lncrna_exon_sites"]),
]
THREE_MERS = ["AAA","AAC","AAG","AAT","GAA","GAC","GAG","GAT",
              "TAA","TAC","TAG","TAT","CAA","CAC","CAG","CAT"]
BASE_COLORS = {"A":"#F4A261","G":"#2A9D8F","T":"#E9C46A","C":"#8D99AE"}
SIMPLE_COLORS = {"RAC":"#2A9D8F","GAT":"#E84855","Others":"#CED4DA"}
REGION_COMBO_COLORS = {
    "3utr-3utr":"#E9C46A","cds-cds":"#2A9D8F","5utr-5utr":"#F4A261",
    "cds-3utr":"#A8DADC","3utr-cds":"#A8DADC","cds-5utr":"#CED4DA",
    "5utr-cds":"#CED4DA","other":"#8D99AE",
}


def _save(fig, outdir, name):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for ext in ("svg","pdf","png"):
        fig.savefig(outdir/f"{name}.{ext}", dpi=150, bbox_inches="tight")
    print(f"  Saved: {outdir}/{name}.[svg/pdf/png]")


def _load_kv(path):
    d = {}
    for line in open(path):
        if line.startswith("#") or line.startswith("metric"):
            continue
        parts = line.strip().split("\t")
        if len(parts)==2:
            try: d[parts[0]]=float(parts[1])
            except ValueError: d[parts[0]]=parts[1]
    return d


def _get(d, keys):
    for k in keys:
        if k in d: return float(d[k])
    return 0.0


# ── stats plot ────────────────────────────────────────────────────────────────

def cmd_stats(args):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    all_stats=[_load_kv(p) for p in args.input]
    if len(all_stats)!=len(args.labels):
        sys.exit("--input and --labels must have the same number of entries")

    # region names present
    region_names=[]
    for rname,rkeys in REGION_KEYS_FALLBACK:
        if rname=="lncrna_exon" and not any(_get(s,rkeys)>0 for s in all_stats):
            continue
        region_names.append(rname)

    sample_pcts=[]
    for s in all_stats:
        counts=[_get(s,next(kk for rn,kk in REGION_KEYS_FALLBACK if rn==rname)) for rname in region_names]
        total=sum(counts) or 1
        sample_pcts.append([100*c/total for c in counts])

    x=np.arange(len(region_names)); n=len(all_stats); w=0.7/max(n,1)
    fig,ax=plt.subplots(figsize=(max(5,2+len(region_names)),4))
    for i,(lbl,pcts) in enumerate(zip(args.labels,sample_pcts)):
        offset=(i-(n-1)/2)*w
        ax.bar(x+offset,pcts,w,color=[REGION_COLORS[r] for r in region_names],
               label=lbl,alpha=0.85,edgecolor="white")
    ax.set_xticks(x); ax.set_xticklabels([r.replace("_","\n") for r in region_names])
    ax.set_ylabel("Percentage of transcript-region sites (%)")
    ax.set_title(f"{args.mod_type} regional distribution")
    if n>1: ax.legend()
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    _save(fig,args.output_dir,"region_distribution"); plt.close(fig)

    rates=[_get(s,["m6A_per_1000A","modification_per_1000A"]) for s in all_stats]
    fig2,ax2=plt.subplots(figsize=(max(4,len(args.labels)*1.2+1),4))
    colors=plt.cm.Set2(np.linspace(0,1,len(args.labels)))
    bars=ax2.bar(range(len(args.labels)),rates,color=colors,edgecolor="white")
    ax2.set_xticks(range(len(args.labels))); ax2.set_xticklabels(args.labels,rotation=20,ha="right")
    ax2.set_ylabel(f"{args.mod_type} sites per 1000 A"); ax2.set_title(f"{args.mod_type} modification rate")
    ax2.bar_label(bars,fmt="%.2f",padding=2,fontsize=9)
    ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)
    _save(fig2,args.output_dir,"modification_rate"); plt.close(fig2)


# ── motif plot ────────────────────────────────────────────────────────────────

def cmd_motif(args):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt, matplotlib.patches as mpatches

    all_m=[_load_kv(p) for p in args.input]
    if len(all_m)!=len(args.labels):
        sys.exit("--input and --labels must have the same number of entries")

    n=len(all_m)
    if args.mode=="simple":
        keys=["RAC","GAT","Others"]; colors=[SIMPLE_COLORS[k] for k in keys]
        x=np.arange(len(keys)); w=0.7/max(n,1)
        fig,ax=plt.subplots(figsize=(5,4))
        for i,(lbl,md) in enumerate(zip(args.labels,all_m)):
            pcts=[md.get(f"{k}_pct",0.0) for k in keys]
            ax.bar(x+(i-(n-1)/2)*w,pcts,w,color=colors,label=lbl,alpha=0.85,edgecolor="white")
        ax.set_xticks(x); ax.set_xticklabels(keys)
        ax.set_ylabel("Percentage of valid motifs (%)")
        ax.set_title(f"{args.mod_type} motif distribution")
        if n>1: ax.legend()
    else:
        x=np.arange(len(THREE_MERS)); w=0.7/max(n,1)
        fig,ax=plt.subplots(figsize=(14,4))
        for i,(lbl,md) in enumerate(zip(args.labels,all_m)):
            pcts=[md.get(f"{m}_pct",0.0) for m in THREE_MERS]
            clrs=[BASE_COLORS[m[0]] for m in THREE_MERS]
            hatch="//" if i%2 else ""
            ax.bar(x+(i-(n-1)/2)*w,pcts,w,color=clrs,alpha=0.85 if i==0 else 0.6,
                   hatch=hatch,edgecolor="white",linewidth=0.3,label=lbl)
        ax.set_xticks(x); ax.set_xticklabels(THREE_MERS,rotation=45,ha="right",fontsize=9)
        ax.set_ylabel("Percentage of valid motifs (%)")
        ax.set_title(f"{args.mod_type} trinucleotide motif distribution")
        base_patches=[mpatches.Patch(color=c,label=f"X={b}-") for b,c in BASE_COLORS.items()]
        ax.legend(handles=base_patches,fontsize=8,ncol=2)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    _save(fig,args.output_dir,"motif_distribution"); plt.close(fig)

    fig2,ax2=plt.subplots(figsize=(max(4,n*1.5+1),4)); w2=0.35
    pos=[md.get("positive_strand",0) for md in all_m]
    neg=[md.get("negative_strand",0) for md in all_m]
    xp=np.arange(n)
    ax2.bar(xp-w2/2,pos,w2,color="#2E86AB",label="+ strand")
    ax2.bar(xp+w2/2,neg,w2,color="#E84855",label="− strand")
    ax2.set_xticks(xp); ax2.set_xticklabels(args.labels,rotation=20,ha="right")
    ax2.set_ylabel(f"Number of {args.mod_type} sites"); ax2.set_title(f"{args.mod_type} sites by strand")
    ax2.legend(); ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)
    _save(fig2,args.output_dir,"motif_strand"); plt.close(fig2)


# ── annotate plot ─────────────────────────────────────────────────────────────

def cmd_annotate(args):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt, pandas as pd

    df=pd.read_csv(args.input,sep="\t",low_memory=False,
                   usecols=lambda c: c in ("region","gene_biotype"))
    pfx=f"{args.species_name} " if args.species_name else ""

    region_counts=df["region"].value_counts()
    regions_all=[r for r in REGION_ORDER if r in region_counts.index]+\
                [r for r in region_counts.index if r not in REGION_ORDER]
    counts_all=[region_counts[r] for r in regions_all]
    colors_all=[REGION_COLORS.get(r,"#999999") for r in regions_all]
    total=sum(counts_all)
    pie_labels=[f"{r}\n({c:,})" for r,c in zip(regions_all,counts_all)]

    fig1,ax1=plt.subplots(figsize=(6,5))
    ax1.pie(counts_all,labels=pie_labels,colors=colors_all,autopct="%1.1f%%",startangle=140,
            pctdistance=0.75,wedgeprops=dict(edgecolor="white",linewidth=1.2),textprops={"fontsize":8})
    ax1.set_title(f"{pfx}{args.mod_type} sites by genomic region\n(total: {total:,})",fontsize=10)
    _save(fig1,args.output_dir,"region_distribution"); plt.close(fig1)

    fig2,ax2=plt.subplots(figsize=(6,4))
    srt=region_counts.sort_values(ascending=True)
    bclrs=[REGION_COLORS.get(r,"#999999") for r in srt.index]
    bars=ax2.barh(srt.index,srt.values,color=bclrs,edgecolor="white")
    ax2.set_xlabel(f"Number of {args.mod_type} sites")
    ax2.set_title(f"{pfx}{args.mod_type} sites by region")
    ax2.bar_label(bars,fmt="%d",padding=3,fontsize=8)
    ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)
    _save(fig2,args.output_dir,"region_bar"); plt.close(fig2)

    bio=df["gene_biotype"].fillna("unknown").replace("","unknown")
    bc=bio.value_counts(); top8=bc.head(8); other=bc.iloc[8:].sum()
    if other>0:
        import pandas as pd_
        top8=pd_.concat([top8,pd_.Series({"other":other})])
    cmap=plt.cm.Set3(np.linspace(0,1,len(top8)))
    bio_labels=[f"{k}\n({v:,})" for k,v in top8.items()]
    fig3,ax3=plt.subplots(figsize=(6,5))
    ax3.pie(top8.values,labels=bio_labels,colors=cmap,autopct="%1.1f%%",startangle=140,
            pctdistance=0.75,wedgeprops=dict(edgecolor="white",linewidth=1.2),textprops={"fontsize":8})
    ax3.set_title(f"{pfx}{args.mod_type} sites by gene biotype",fontsize=10)
    _save(fig3,args.output_dir,"biotype_distribution"); plt.close(fig3)


# ── conservation plot ─────────────────────────────────────────────────────────

def cmd_conservation(args):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt, matplotlib.patches as mpatches, pandas as pd

    sd=Path(args.summary_dir)
    sf=sd/"pair_summary.tsv"; rf=sd/"pair_region_breakdown.tsv"

    if sf.exists():
        df_sum=pd.read_csv(sf,sep="\t")
        df_sum["pair"]=df_sum["SpeciesA"]+" vs\n"+df_sum["SpeciesB"]
        df_sum=df_sum[df_sum["Conserved_m6A_sites"]>=args.min_sites]
        if len(df_sum):
            fig1,ax1=plt.subplots(figsize=(max(4,len(df_sum)*1.8+1),4))
            clrs=plt.cm.Set2(np.linspace(0,1,len(df_sum)))
            bars=ax1.bar(range(len(df_sum)),df_sum["Conserved_m6A_sites"],color=clrs,edgecolor="white")
            ax1.set_xticks(range(len(df_sum))); ax1.set_xticklabels(df_sum["pair"].tolist(),rotation=20,ha="right")
            ax1.set_ylabel(f"Conserved {args.mod_type} sites")
            ax1.set_title(f"Cross-species conserved {args.mod_type} sites")
            ax1.bar_label(bars,fmt="%d",padding=2,fontsize=9)
            ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False)
            _save(fig1,args.output_dir,"conservation_summary"); plt.close(fig1)

    if rf.exists():
        df_reg=pd.read_csv(rf,sep="\t")
        df_reg["pair"]=df_reg["spA"]+" vs\n"+df_reg["spB"]
        pair_totals=df_reg.groupby("pair")["count"].sum()
        valid_pairs=pair_totals[pair_totals>=args.min_sites].index.tolist()
        df_reg=df_reg[df_reg["pair"].isin(valid_pairs)]
        if len(df_reg):
            top_combos=df_reg.groupby("region_combo")["count"].sum().sort_values(ascending=False)
            main_combos=top_combos.head(6).index.tolist()
            other_combos=top_combos.iloc[6:].index.tolist()
            pairs=df_reg["pair"].unique().tolist()
            fig2,ax2=plt.subplots(figsize=(max(5,len(pairs)*2+1),5))
            bottoms=np.zeros(len(pairs)); legend_patches=[]
            for combo in main_combos:
                sub=df_reg[df_reg["region_combo"]==combo]
                vals=[sub[sub["pair"]==p]["count"].sum() for p in pairs]
                clr=REGION_COMBO_COLORS.get(combo,"#999999")
                ax2.bar(range(len(pairs)),vals,bottom=bottoms,color=clr,edgecolor="white",linewidth=0.5)
                bottoms+=np.array(vals,dtype=float)
                legend_patches.append(mpatches.Patch(color=clr,label=combo))
            if other_combos:
                ov=[df_reg[(df_reg["pair"]==p)&(df_reg["region_combo"].isin(other_combos))]["count"].sum() for p in pairs]
                ax2.bar(range(len(pairs)),ov,bottom=bottoms,color=REGION_COMBO_COLORS["other"],edgecolor="white",linewidth=0.5)
                legend_patches.append(mpatches.Patch(color=REGION_COMBO_COLORS["other"],label="other"))
            ax2.set_xticks(range(len(pairs))); ax2.set_xticklabels(pairs,rotation=20,ha="right")
            ax2.set_ylabel(f"Conserved {args.mod_type} sites")
            ax2.set_title(f"Conserved {args.mod_type} sites by region pair")
            ax2.legend(handles=legend_patches,fontsize=8,bbox_to_anchor=(1.01,1),loc="upper left")
            ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)
            _save(fig2,args.output_dir,"conservation_region"); plt.close(fig2)


# ── CLI ────────────────────────────────────────────────────────────────────────

def main():
    ap=argparse.ArgumentParser(description="pm6a_plot — visualization for plantm6a outputs")
    sub=ap.add_subparsers(dest="cmd",required=True)

    sp=sub.add_parser("stats",help="Plot stats TSV output")
    sp.add_argument("--input",nargs="+",required=True)
    sp.add_argument("--labels",nargs="+",required=True)
    sp.add_argument("--output-dir",required=True)
    sp.add_argument("--style",choices=["bar","pie"],default="bar")
    sp.add_argument("--mod-type",default="m6A")
    sp.set_defaults(func=cmd_stats)

    mp=sub.add_parser("motif",help="Plot motif TSV output")
    mp.add_argument("--input",nargs="+",required=True)
    mp.add_argument("--labels",nargs="+",required=True)
    mp.add_argument("--output-dir",required=True)
    mp.add_argument("--mode",choices=["simple","complete"],default="simple")
    mp.add_argument("--mod-type",default="m6A")
    mp.set_defaults(func=cmd_motif)

    anp=sub.add_parser("annotate",help="Plot annotate-sites TSV output")
    anp.add_argument("--input",required=True)
    anp.add_argument("--output-dir",required=True)
    anp.add_argument("--species-name",default="")
    anp.add_argument("--mod-type",default="m6A")
    anp.set_defaults(func=cmd_annotate)

    cp=sub.add_parser("conservation",help="Plot summarize-conservation output")
    cp.add_argument("--summary-dir",required=True)
    cp.add_argument("--output-dir",required=True)
    cp.add_argument("--min-sites",type=int,default=0)
    cp.add_argument("--mod-type",default="m6A")
    cp.set_defaults(func=cmd_conservation)

    args=ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
