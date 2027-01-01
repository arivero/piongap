"""Convert the edited Markdown to the complete XeLaTeX source."""
from pathlib import Path
import json
import re
import subprocess
import sys

root=Path(__file__).resolve().parent
def pandoc(*args, data=None):
    return subprocess.check_output(["pandoc",*args],cwd=root,input=data).decode()
ast=json.loads(pandoc("paper.md","-f","markdown+tex_math_dollars","-t","json"))
def plain(obj):
    if isinstance(obj,list): return "".join(plain(x) for x in obj)
    if not isinstance(obj,dict): return ""
    typ=obj.get("t"); val=obj.get("c")
    if typ=="Str": return val
    if typ in ("Space","SoftBreak","LineBreak"): return " "
    if typ=="Math": return val[1]
    return plain(val)
def raw(s): return {"t":"RawBlock","c":["latex",s]}
def inline(s): return {"t":"RawInline","c":["latex",s]}
labels=["Goal and overview","What is being matched?","Two theories and the mass gap","One electron in QED","An electron and a muon","Two colours, one flavour","Two colours, two flavours","Adding electric charge","General colour rank","Infinite colour","Three colours and the nuclear force","Three colours and a photon","Ultraviolet completeness","Other spacetime dimensions","The four-dimensional constructions","Conclusions","Mixing and chiral forces"]
def contents():
    left=[];right=[]
    for i,name in enumerate(labels,1):
        key="A" if i==17 else str(i)
        (left if i<=9 else right).append(r"\tocrow{sec"+key+"}{"+key+r"\enspace "+name+"}{}")
    return (r"\par\addvspace{7mm}{\Large\bfseries\color{ink}Contents\par}\vspace{2mm}"+"\n"
            +r"{\small\setlength{\parskip}{3.1pt}\begin{minipage}[t]{.484\linewidth}"+"\n"
            +"\n".join(left)+r"\end{minipage}\hfill\begin{minipage}[t]{.484\linewidth}"+"\n"
            +"\n".join(right)+r"\end{minipage}}\clearpage")
def alter(x):
    if isinstance(x,list):
        for v in x: alter(v)
    elif isinstance(x,dict):
        if x.get("t")=="Image":
            attr,alt,target=x["c"]
            target[0]=str(Path(target[0]).with_suffix(".pdf"))
            attr[2].append(["width","96%"])
        for v in x.values(): alter(v)
blocks=[]
for block in ast["blocks"]:
    kind=block["t"]
    if kind=="Header":
        level,attr,title=block["c"];name=plain(title)
        if name=="Solved exercises":
            blocks.append(raw(r"\exsection"));continue
        if level==2 and name!="Abstract":
            key="A" if name.startswith("Appendix") else name.split(".",1)[0]
            if key=="1": blocks.append(raw(contents()))
            if key=="A": blocks.append(raw(r"\clearpage"))
            else: blocks.append(raw(r"\FloatBarrier\Needspace{7\baselineskip}"))
            attr[0]="sec"+key
            mark="Appendix A" if key=="A" else "Section "+key
            block["c"][0]=1
            blocks.extend([block,raw(r"\markright{"+mark+"}")]);continue
        if level==3: blocks.append(raw(r"\Needspace{5\baselineskip}"))
        block["c"][0]=level-1
    if kind=="Para":
        seq=block["c"]
        if seq and seq[0].get("t")=="Strong" and " • " in plain(seq[0]):
            original=seq[0]["c"]; j=next(i for i,v in enumerate(original) if v.get("t")=="Str" and v["c"]=="•")
            ident=plain(original[:j]).strip()
            title=original[j+1:]
            while title and title[0]["t"]=="Space":title=title[1:]
            seq[:1]=[inline(r"\exnum{"+ident+"}"),{"t":"Strong","c":title}]
            blocks.append(raw(r"\Needspace{5\baselineskip}"))
        elif seq and seq[0].get("t")=="Emph" and plain(seq[0])=="Solution.":
            seq[0]=inline(r"\sol{}")
    alter(block)
    blocks.append(block)
ast["blocks"]=blocks
body=pandoc("-f","json","-t","latex","--wrap=none",data=json.dumps(ast).encode())
# Pin figures to their discussion; the PDF remains vector throughout.
body=body.replace(r"\begin{figure}",r"\begin{figure}[htbp]")
body=body.replace(r"width=0.96\textwidth,height=\textheight",r"width=0.96\linewidth,keepaspectratio")
body=body.replace(r"\boldsymbol",r"\symbfit")
template=(root/"layout.tex.in").read_text()
output = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "paper-a4.tex"
output.write_text(template.replace("@@BODY@@",body))
