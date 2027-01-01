// No packages. See photon-norm.md for conventions and primary sources.
'use strict';
const assert = require('node:assert/strict');
const hbar = 6.582119569e-19; // keV s
const pdg = {tau:[8.43e-17, .13e-17], br:[.98823, .00034],
             pi:[134.9768, .0005], eta:[547.862, .017], prime:[957.78, .06],
             ge:[.515, .018], gp:[4.34, .14]}; // MeV for masses, keV for widths
const lat = {x:[1.061,.038], y:[1.107,.023], k:[1.1995,.0044]};
function point(d,offset=0) {
  return Object.fromEntries(Object.entries(d).map(([name,[v,s]])=>[name,v+offset*s]));
}
function theory({x,y,k}) { return [25/(9*x*x), 2/(9*(y*k)**2)]; }
function data({tau,br,pi,eta,prime,ge,gp}) {
  const pion=hbar*br/tau;
  return [ge/pion*(pi/eta)**3, gp/pion*(pi/prime)**3];
}
const sum = a=>a.reduce((s,v)=>s+v,0);
// Sharp linearized uncertainty span over PSD covariances of fixed diagonal.
function propagate(label,terms) {
  const sizes=terms.map(Math.abs), upper=sum(sizes);
  const lower=Math.max(0,2*Math.max(...sizes)-upper);
  console.log(label,'signed sensitivities',terms,'range',lower,upper,
              'diagonal example',Math.hypot(...terms));
  return [lower,upper];
}
function gradient(d, f, expected) {
  const p=point(d);
  for (const [i,name] of Object.keys(p).entries()) {
    const step=p[name]*1e-5;
    const g=(sum(f({...p,[name]:p[name]+step}))-sum(f({...p,[name]:p[name]-step})))/(2*step);
    assert.ok(Math.abs(g*d[name][1]-expected[i])<1e-8, name);
  }
}
function compare(d,l) {
  const [a,b]=data(point(d)),[u,v]=theory(point(l)),E=a+b,T=u+v;
  console.log('pion width (keV)',hbar*d.br[0]/d.tau[0], 'data',a,b,E,'theory',u,v,T,'E-T',E-T);
  const sensitivities=(p,j)=>Object.values(p).map(([mean,sigma],i)=>j[i]*sigma/mean);
  const dataTerms=sensitivities(d,[E,-E,3*E,-3*a,-3*b,a,b]);
  const fitTerms=sensitivities(l,[-2*u,-2*v,-2*v]);
  gradient(d,data,dataTerms); gradient(l,theory,fitTerms);
  const obs=propagate('data',dataTerms), pred=propagate('lattice',fitTerms);
  console.log('E-T independent blocks',obs.map((s,i)=>Math.hypot(s,pred[i])));
  const [low]=propagate('E-T unrestricted',[...dataTerms,...fitTerms.map(x=>-x)]);
  console.log('max absolute standardized residual',Math.abs(E-T)/low);
  console.log('theory, marginal box',sum(theory(point(l,+1))),sum(theory(point(l,-1))));
  const measured=sign=>{
    const p=point(d);
    for(const [i,name] of Object.keys(p).entries())p[name]+=sign*Math.sign(dataTerms[i])*d[name][1];
    return sum(data(p));
  };
  console.log('data, marginal box',measured(-1),measured(1));
  console.log('x required at central y,k',5/(3*Math.sqrt(E-v)));
}
compare(pdg,lat);
console.log('Alternate PDG direct averages, same pion inputs');
compare({...pdg,ge:[.516,.018],gp:[4.28,.19]},lat);
console.log('Historical central values, common pi0 partial width 0.007714 keV');
console.log(sum(data({...point(pdg),ge:.516,br:1,tau:hbar/.007714})),
            sum(theory({x:1.07,y:1.34,k:1})));
