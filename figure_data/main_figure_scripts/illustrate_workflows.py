#!/usr/bin/env python3
"""Illustrate Fig. 1(a), the definition inset of Fig. 3(a), and the TOC.

Original quantitative panels are retained as PDF vectors. Only the specified
schematic rectangles are replaced. Molecular coordinates are from rxn009380;
all network, branching and energy-profile icons are conceptual illustrations.
Run from any directory: python analysis/illustrate_workflows.py
"""
from pathlib import Path
import hashlib
import itertools
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Rectangle
import numpy as np
import pymupdf as fitz

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT
INPUT = ROOT / "inputs/figure_design"
OUT = ROOT / "preview/figure_design"
OUT.mkdir(parents=True, exist_ok=True)
FIGURES = PROJECT / "figures"
RED = "#C8372D"
PRE = "#E9A29B"
BLUE = "#536F8C"
TEAL = "#5D8C82"
INK = "#25333F"
GRAY = "#5A646D"
LIGHT = "#D4DEE5"
TIERS = ["#0072B2", "#E69F00", "#CC79A7"]

plt.rcParams.update({
    "font.family": "Arial", "font.size": 6.4, "text.color": INK,
    "pdf.fonttype": 42, "svg.fonttype": "none", "mathtext.fontset": "custom",
    "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold", "mathtext.cal": "Arial",
    "mathtext.sf": "Arial", "mathtext.tt": "Arial", "savefig.dpi": 400,
})


def canvas(w, h):
    fig = plt.figure(figsize=(w / 72, h / 72), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, w), ylim=(0, h), aspect="equal")
    ax.axis("off")
    return fig, ax


def text(ax, x, y, s, size=6.4, color=INK, weight="normal", ha="center", **kw):
    return ax.text(x, y, s, fontsize=size, color=color, fontweight=weight,
                   ha=ha, va="center", linespacing=1.15, zorder=12, **kw)


def arrow(ax, a, b, color=GRAY, lw=.75, style="-|>", scale=5.5, **kw):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle=style, mutation_scale=scale,
                 linewidth=lw, color=color, shrinkA=0, shrinkB=0, zorder=7, **kw))


def card(ax, x, y, w, h, color=BLUE, fill="#F4F7FA", radius=3):
    ax.add_patch(FancyBboxPatch((x, y), w, h,
                 boxstyle=f"round,pad=0,rounding_size={radius}",
                 linewidth=.55, edgecolor=color, facecolor=fill, zorder=0))


def sphere(ax, x, y, radius, color, edge=INK):
    # Vector highlights retain sharp contours at the final print size.
    ax.add_patch(Circle((x, y), radius, fc=color, ec=edge, lw=.35, zorder=5))
    ax.add_patch(Circle((x-radius*.25, y+radius*.28), radius*.43,
                       fc="white", ec="none", alpha=.32, zorder=6))
    ax.add_patch(Circle((x-radius*.30, y+radius*.35), radius*.16,
                       fc="white", ec="none", alpha=.72, zorder=6))


def molecule(ax, name, cx, cy, w, h):
    lines = (INPUT / (name + ".xyz")).read_text().splitlines()
    n = int(lines[0])
    elems = [s.split()[0] for s in lines[2:2+n]]
    xyz = np.array([[float(v) for v in s.split()[1:4]] for s in lines[2:2+n]])
    xyz -= xyz.mean(axis=0)
    # Orient every structure against the reactant for visual continuity.
    rlines = (INPUT / "r009380.xyz").read_text().splitlines()
    rxyz = np.array([[float(v) for v in s.split()[1:4]] for s in rlines[2:2+n]])
    rxyz -= rxyz.mean(axis=0)
    _, _, basis = np.linalg.svd(rxyz)
    xy = xyz @ basis[:2].T
    if np.ptp(xy[:, 1]) > np.ptp(xy[:, 0]):
        xy = xy[:, [1, 0]]
    scale = min(w/(np.ptp(xy[:, 0])+1.0), h/(np.ptp(xy[:, 1])+1.0))
    xy = (xy-(xy.max(0)+xy.min(0))/2)*scale+[cx, cy]
    cov = {"H": .31, "C": .76, "N": .71, "O": .66}
    colors = {"H": "#F6F8FA", "C": "#64727D", "N": "#4E6EAB", "O": RED}
    for i, j in itertools.combinations(range(n), 2):
        distance = np.linalg.norm(xyz[i]-xyz[j])
        if distance < 1.25*(cov[elems[i]]+cov[elems[j]]):
            ax.plot(*zip(xy[i], xy[j]), color="#667582", lw=1.5,
                    solid_capstyle="round", zorder=2)
            ax.plot(*zip(xy[i]+[0,.25], xy[j]+[0,.25]), color="#C8D1D7", lw=.45,
                    solid_capstyle="round", zorder=3)
    for i in np.argsort(xyz @ basis[2]):
        radius = max(.85, scale*(.15 if elems[i]=="H" else .25))
        sphere(ax, *xy[i], radius, colors[elems[i]])


def network(ax, x, y, w, h):
    ax.imshow(plt.imread(INPUT / "model_network.png"),
              extent=(x,x+w,y,y+h), interpolation="lanczos", zorder=2)


def mini_network(ax, x, y, color):
    cols = [[(x-5,y-4),(x-5,y+4)], [(x,y-6),(x,y),(x,y+6)],
            [(x+5,y-3),(x+5,y+3)]]
    for a,b in zip(cols,cols[1:]):
        for p,q in itertools.product(a,b):
            ax.plot(*zip(p,q),color=color,lw=.5,alpha=.7,zorder=3)
    for col in cols:
        for xx,yy in col:
            sphere(ax,xx,yy,1.4,color)


def energy_ledger(ax, x, y, w=24, h=30):
    for dx,dy in [(3,3),(1.5,1.5),(0,0)]:
        card(ax,x+dx,y+dy,w,h,color=LIGHT,fill="white",radius=1.3)
    for j,label in enumerate([r"$E_{\mathrm{R}}$",r"$E_{\mathrm{TS}}$",r"$E_{\mathrm{P}}$"]):
        yy=y+h-6-j*9
        text(ax,x+5,yy,label,size=6)
        ax.plot([x+12,x+w-3],[yy,yy],lw=1.4,color=[BLUE,RED,TEAL][j],solid_capstyle="round")


def branches(ax, x, y, w=22, h=26, labels=False):
    sphere(ax,x,y,2.5,BLUE)
    for j,dy in enumerate([h/2,0,-h/2]):
        col=[RED,BLUE,TEAL][j]
        arrow(ax,(x+3,y),(x+w-3,y+dy),color=col,lw=.8,scale=4)
        sphere(ax,x+w,y+dy,2,col)
        if labels:
            text(ax,x+w+5,y+dy,rf"TS$_{j+1}$",size=6,ha="left",color=col)


def profile(ax,x,y,w,h,color=RED,amp=.8,endpoint=.12,lw=1):
    # A smooth energy-profile icon, explicitly not a calculated reaction path.
    t=np.linspace(0,1,160)
    baseline=.13+(endpoint-.13)*(3*t*t-2*t*t*t)
    curve=baseline+(amp-.13)*(16*t*t*(1-t)*(1-t))**2
    ax.plot(x+w*t,y+h*curve,color=color,lw=lw,solid_capstyle="round",zorder=4)


def barriers_icon(ax,x,y):
    ax.plot([x-10,x-10,x+11],[y+10,y-9,y-9],color=GRAY,lw=.55)
    profile(ax,x-8,y-7,18,18,amp=.72,lw=1.1)
    arrow(ax,(x+1,y-4),(x+1,y+5.7),color=BLUE,style="<->",scale=3.5,lw=.6)


def ranking_icon(ax,x,y):
    for j,(w,col) in enumerate([(10,RED),(15,BLUE),(20,TEAL)]):
        yy=y+7-j*7
        text(ax,x-9,yy,str(j+1),size=6,color=col)
        ax.add_patch(FancyBboxPatch((x-4,yy-1.7),w,3.4,
                    boxstyle="round,pad=0,rounding_size=.8",fc=col,ec="none"))


def clock_icon(ax,x,y):
    ax.add_patch(Circle((x,y),9,fc="white",ec=BLUE,lw=1))
    ax.plot([x,x,x+5],[y+5.5,y,y+2.2],color=BLUE,lw=1,solid_capstyle="round")
    for dx,dy in [(0,7),(0,-7),(7,0),(-7,0)]:
        ax.plot([x+dx*.8,x+dx],[y+dy*.8,y+dy],color=BLUE,lw=.6)
    arrow(ax,(x+6,y-8),(x+12,y-3),color=RED,lw=1,scale=4)


def review_icon(ax,x,y,color=TEAL):
    ax.add_patch(Circle((x-1,y+1),6.8,fc="white",ec=color,lw=1.1,zorder=4))
    ax.plot([x+4,x+9],[y-4,y-9],color=color,lw=2.3,solid_capstyle="round")
    text(ax,x-1,y+1,"Δ",size=8.5,color=color,weight="bold")


def export(fig,stem):
    for suffix in ["pdf","svg","png"]:
        fig.savefig(OUT/f"{stem}.{suffix}",dpi=400,facecolor="white")
    p=OUT/f"{stem}.svg"
    p.write_text("\n".join(s.rstrip() for s in p.read_text().splitlines())+"\n")
    plt.close(fig)


def fig1_workflow():
    fig,ax=canvas(286,157)
    # Reference data and the grouping used to evaluate pathway competition.
    card(ax,1,57,88,99,color=LIGHT,fill="#F3F6F9")
    text(ax,45,147,"rRDB7 references",size=7.1,weight="bold")
    molecule(ax,"r009380",27,120,43,32)
    energy_ledger(ax,58,105,22,28)
    text(ax,45,96,"R / TS / P geometries",size=6.1)
    text(ax,45,86,"CCSD(T)-F12a energies",size=6.1)
    text(ax,45,76,"11,916 complete reactions",size=6.3)
    xpos=7
    for frac,col,lab in zip([.436,.409,.155],TIERS,["44%","41%","15%"]):
        width=76*frac
        ax.add_patch(Rectangle((xpos,61),width,8,fc=col,ec="white",lw=.3))
        text(ax,xpos+width/2,65,lab,size=6,color="white")
        xpos+=width
    card(ax,1,15,88,34,color=LIGHT,fill="#F3F6F9")
    text(ax,45,42,"Pathway benchmark",size=6.7,weight="bold")
    branches(ax,8,27,13,12)
    text(ax,55,30,"1,155 reactants",size=6)
    text(ax,55,20,"72,509 non-tied pairs",size=6)
    arrow(ax,(45,56),(45,50),color=BLUE,scale=4)
    # A visual model illustration, with the training facts kept in readable type.
    card(ax,101,57,79,99,color="#DCABA7",fill="#FCF2F0")
    text(ax,140.5,146,"PARC",size=10,color=RED,weight="bold")
    network(ax,110,94,61,41)
    text(ax,140.5,88,"Fine-tuned from UMA",size=6.2)
    text(ax,140.5,77,"9,534 reactions",size=6.4,weight="bold")
    text(ax,140.5,65,"CC energies; no forces",size=6.1)
    arrow(ax,(90,110),(100,110),color=GRAY)
    card(ax,101,15,79,34,color=LIGHT,fill="white")
    text(ax,140.5,41,"One total-energy model",size=6.4,weight="bold")
    for x,s in zip([115,140.5,166],[r"$E_{\mathrm{R}}$",r"$E_{\mathrm{TS}}$",r"$\sum E_{\mathrm{P}}$"]):
        text(ax,x,25,s,size=8,color=RED)
    arrow(ax,(140.5,56),(140.5,50),color=RED,scale=4)
    # Four output concepts, each with a distinct scientific icon.
    specs=[(118,"Barriers &\nreaction energies",barriers_icon),
           (81,"Competing\npathway ranking",ranking_icon),
           (44,"Kinetic\nimplications",clock_icon),
           (7,"Δ: reference\nreliability flag",review_icon)]
    ax.plot([181,188],[110,110],color=RED,lw=.8)
    ax.plot([188,188],[24,135],color=RED,lw=.8)
    for y,label,icon in specs:
        card(ax,195,y,90,34,color=LIGHT,fill="white")
        icon(ax,210,y+17)
        text(ax,251,y+17,label,size=6.3,weight="medium")
        arrow(ax,(188,y+17),(194,y+17),color=RED,scale=4.3)
    # Dashed branch distinguishes evaluation from learning.
    ax.plot([45,45,188,188],[14,3,3,24],color=BLUE,lw=.65,ls=(0,(2.5,2)))
    text(ax,117,5.5,"evaluate pathway competition",size=6,color=BLUE,
         bbox=dict(facecolor="white",edgecolor="none",pad=.3))
    export(fig,"Fig1a_workflow")


def fig3_definition():
    fig,ax=canvas(246,63)
    molecule(ax,"r009380",19,35,37,28)
    text(ax,24,12,"Same R / TS / P",size=6)
    text(ax,24,4,"geometries",size=6,color=GRAY)
    ax.plot([39,45,45],[34,34,50],color=BLUE,lw=.6)
    ax.plot([45,45],[34,21],color=BLUE,lw=.6)
    arrow(ax,(45,50),(52,50),color=BLUE,scale=4)
    arrow(ax,(45,21),(52,21),color=BLUE,scale=4)
    mini_network(ax,61,50,PRE)
    mini_network(ax,61,21,RED)
    text(ax,73,53,"Pretrained UMA",size=6.4,weight="bold",ha="left")
    text(ax,73,42,"ωB97M-V",size=6,color=GRAY,ha="left")
    text(ax,73,24,"PARC",size=6.4,weight="bold",color=RED,ha="left")
    text(ax,73,13,"CCSD(T)-F12a",size=6,color=GRAY,ha="left")
    ax.plot([129,136,136],[49,49,21],color=GRAY,lw=.6)
    ax.plot([129,136],[21,21],color=GRAY,lw=.6)
    arrow(ax,(136,35),(144,35),color=GRAY,scale=4)
    text(ax,195,55,r"Δ = $E^{‡}_{\mathrm{pre}} - E^{‡}_{\mathrm{PARC}}$",size=7.6,weight="bold")
    ax.plot([151,151,207],[42,13,13],lw=.5,color=LIGHT)
    profile(ax,153,13,53,28,color=PRE,amp=.85,lw=1.1)
    profile(ax,153,13,53,28,color=RED,amp=.45,lw=1.1)
    arrow(ax,(181,26),(181,36),color=GRAY,style="<->",scale=3.3,lw=.6)
    review_icon(ax,225,29)
    text(ax,195,4,"Two inferences; no reference value",size=6,color=GRAY)
    export(fig,"Fig3a_definition")


def toc():
    fig,ax=canvas(234,126)
    text(ax,9,115,"PARC",size=13.3,color=RED,weight="bold",ha="left")
    text(ax,61,115,"Coupled-cluster learning\nfor competing reaction pathways",size=7.5,ha="left")
    ax.plot([8,226],[102,102],color=LIGHT,lw=.65)
    text(ax,34,95,"Shared reactant",size=6.7,weight="bold")
    molecule(ax,"r009380",24,67,42,33)
    # One reactant can access several transition states: branches are illustrative.
    for yy,col in [(81,RED),(66,BLUE),(51,TEAL)]:
        arrow(ax,(42,67),(56,yy),color=col,scale=4,lw=.7)
        sphere(ax,59,yy,2.4,col)
    text(ax,34,40,"Competing channels",size=6.1,color=GRAY)
    arrow(ax,(65,66),(76,66),color=GRAY,scale=6,lw=.9)
    text(ax,107,95,"Learn energies",size=6.7,weight="bold")
    network(ax,78,52,59,39.3)
    text(ax,107,48,"UMA → PARC",size=7.1,color=RED,weight="bold")
    text(ax,107,39,"CC energy fine-tuning",size=6,color=GRAY)
    arrow(ax,(138,66),(149,66),color=RED,scale=6,lw=.9)
    text(ax,190,95,"Rank pathways",size=6.7,weight="bold")
    ax.plot([153,153,228],[86,49,49],color=GRAY,lw=.55)
    profile(ax,156,50,68,36,color=BLUE,amp=.85,endpoint=.12,lw=1.1)
    profile(ax,156,50,68,36,color=TEAL,amp=.64,endpoint=.03,lw=1.1)
    profile(ax,156,50,68,36,color=RED,amp=.39,endpoint=.20,lw=1.6)
    text(ax,191,40,"Reaction coordinate",size=6,color=GRAY)
    # Headline outcomes are measured in the manuscript, not derived from the icons.
    for x,w in [(5,73),(81,73),(157,72)]:
        card(ax,x,4,w,26,color="#E2E7EB",fill="#F5F7F9",radius=2)
    text(ax,41.5,22,r"<1 kcal mol$^{-1}$",size=7.6,color=RED,weight="bold")
    text(ax,41.5,11,"Barrier MAE",size=6.3)
    text(ax,117.5,22,"98.4% correct",size=7.6,color=RED,weight="bold")
    text(ax,117.5,11,r"Pairs: 2–5 kcal mol$^{-1}$",size=6)
    review_icon(ax,167,17)
    text(ax,200,22,"Δ flags",size=7.2,color=TEAL,weight="bold")
    text(ax,200,11,"reference quality",size=6)
    export(fig,"TOC")
    for ext in ["pdf","svg","png"]:
        (FIGURES/f"TOC.{ext}").write_bytes((OUT/f"TOC.{ext}").read_bytes())


def replace_schematic(name,stem,rect,clear=None):
    original=fitz.open(FIGURES/f"{name}.pdf")
    page=original[0]
    box=fitz.Rect(rect)
    # ``clear`` is the area of the original schematic; ``rect`` is where the new one goes.
    page.add_redact_annot(fitz.Rect(clear or rect),fill=(1,1,1))
    # Delete only original schematic content, retaining every surrounding vector.
    page.apply_redactions(images=2,graphics=1,text=0)
    replacement=fitz.open(OUT/f"{stem}.pdf")
    page.show_pdf_page(box,replacement,0,keep_proportion=False)
    original.save(FIGURES/f"{name}_composite.pdf",garbage=4,deflate=True)
    replacement.close()
    original.close()
    (FIGURES/f"{name}_composite.pdf").replace(FIGURES/f"{name}.pdf")
    doc=fitz.open(FIGURES/f"{name}.pdf")
    doc[0].get_pixmap(dpi=300).save(FIGURES/f"{name}.png")
    # Retain editable vector labels in the panel SVG and full-figure vector PDF.
    # A standalone full-figure SVG is supplied as a scalable preview as well.
    svg=doc[0].get_svg_image(text_as_path=False)
    (FIGURES/f"{name}.svg").write_text("\n".join(s.rstrip() for s in svg.splitlines())+"\n")
    doc.close()


def verify_unchanged_panels():
    report={}
    # These rectangles include all quantitative marks, axes, annotations and legends.
    areas={"Fig1":{"b":(297,0,504,185),"c_d":(0,186,504,378)},
           "Fig3":{"a_distribution":(0,77,265,190),"b":(270,0,504,190),
                   "c_d":(0,190,504,372.96)}}
    for name,boxes in areas.items():
        before=fitz.open(INPUT/f"{name}_before.pdf")
        after=fitz.open(FIGURES/f"{name}.pdf")
        assert before[0].rect==after[0].rect
        report[name]={}
        for panel,box in boxes.items():
            a=before[0].get_pixmap(matrix=fitz.Matrix(4,4),clip=fitz.Rect(box),alpha=False)
            b=after[0].get_pixmap(matrix=fitz.Matrix(4,4),clip=fitz.Rect(box),alpha=False)
            assert a.width==b.width and a.height==b.height
            diff=np.abs(np.frombuffer(a.samples,np.uint8).astype(int)-np.frombuffer(b.samples,np.uint8))
            report[name][panel]={"changed_components":int(np.count_nonzero(diff)),
                                 "max_difference":int(diff.max()),
                                 "sha256_before":hashlib.sha256(a.samples).hexdigest(),
                                 "sha256_after":hashlib.sha256(b.samples).hexdigest()}
            assert not diff.any(),(name,panel,report[name][panel])
    (OUT/"quantitative_panel_verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    fig1_workflow()
    fig3_definition()
    toc()
    replace_schematic("Fig1","Fig1a_workflow",(17,14,303,171))
    replace_schematic("Fig3","Fig3a_definition",(19,12,265,75))
