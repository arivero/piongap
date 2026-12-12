"""Test the self-contained HTML lesson against the continuum Bessel formulas.

With --chrome also exercise the controls in a temporary local headless page.
No web service or JS packages are needed.
"""

import argparse
import json
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from scipy.special import k0

HTML=Path(__file__).with_name("lesson.html").read_text()


def numerical():
    script=HTML.split("<script>")[1].split("</script>")[0]
    code=script[script.index("const coshNodes"):script.index("function meaning")]
    code+="""
let results=[];
for(let i=0;i<=40;i++)for(let j=0;j<=40;j++)for(const t of [1,2.25,8,12,24,25])
  results.push(logReadings(i/20,j/20,t));
console.log(JSON.stringify(results));
"""
    result=json.loads(subprocess.check_output(["node","-e",code],text=True))
    def part(m,t,cosine):
        if m==0:
            return -np.log(t), 1/(t*t*(1+t*t))
        func=np.cosh if cosine else np.sinh
        a,b,c=k0(m*np.array([1.,t,np.hypot(1.,t)]))
        out=.5*(np.exp(-2*a)*np.sinh(b+c)**2+np.exp(2*a)*np.sinh(b-c)**2)
        return np.log(func(b)), out/func(a)**2
    exact=[]
    for i in range(41):
        for j in range(41):
            for t in (1,2.25,8,12,24,25):
                one,u=part(i/20,t,True)
                two,v=part(j/20,t,False)
                exact.append([one+two,np.log(u+v+u*v)])
    error=np.max(abs(np.asarray(result)-exact))
    assert error<1.e-10
    print(len(result),"readings agree with SciPy, max log error",error)


def browser(executable):
    tests="""<script>
let ok=true;
function check(m,u){
   let a=Number(byId("full").textContent),b=Number(byId("history").textContent);
   ok=ok && Math.abs(a-Math.min(m,u))<1e-8 && Math.abs(b-Math.min(2*m,u))<1e-8;
   ok=ok && !/NaN|Infinity/.test(byId("plot").innerHTML);
}
cases.forEach(button=>{button.click();check(+button.dataset.m,+button.dataset.u);});
for(let [m,u,t] of [[0,0,1],[.3,.6,12.25],[.05,2,24],[2,.05,12],[2,2,1]]){
  for(const [id,value] of [["M",m],["mu",u],["t",t]]){
    byId(id).value=value;byId(id).dispatchEvent(new Event("input"));
  }
  check(m,u);
}
document.body.setAttribute("data-tested",ok && document.documentElement.scrollWidth<=innerWidth?"yes":"no");
</script>"""
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)/"lesson_test.html"
        path.write_text(HTML.replace("</body>",tests+"</body>"))
        for width in (410,1240):
            output=subprocess.check_output([executable,"--headless=new","--disable-gpu",
                "--disable-background-networking","--no-first-run","--no-default-browser-check",
                "--user-data-dir="+d+"/profile","--window-size="+str(width)+",1000",
                "--dump-dom",path.as_uri()],text=True)
            assert 'data-tested="yes"' in output
            print("Example buttons, sliders, chart and width check passed at",width)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chrome")
    args=parser.parse_args()
    numerical()
    if args.chrome:
        browser(args.chrome)
