// Read existing independent samples once. The repeated estimates in the
// extension's z4x6 and z4x8 directories come from the original band runs.
'use strict';
const fs = require('node:fs');
const path = require('node:path');
const assert = require('node:assert/strict');

function rows(file) {
  const lines=fs.readFileSync(path.join(__dirname,file),'utf8').trim().split('\n');
  const keys=lines.shift().split('\t');
  return lines.map(line=>{
    const v=line.split('\t');
    return Object.fromEntries(keys.map((k,i)=>[k,i<keys.length && isNaN(+v[i])?v[i]:+v[i]]));
  });
}
function summary(tag) {
  const data=rows(tag+'/summary.tsv');
  return Object.fromEntries(data.map(row=>[row.quantity,row]));
}
function reference(samples) {
  const w=samples.map(([,sigma])=>1/sigma**2);
  const total=w.reduce((x,y)=>x+y);
  const mean=samples.reduce((s,[x],i)=>s+w[i]*x,0)/total;
  const se=Math.sqrt(1/total);
  const chi2=samples.reduce((s,[x],i)=>s+w[i]*(x-mean)**2,0);
  return {mean,se,chi2,df:samples.length-1};
}
const ref = require('../../refinement/results.json');
const j=ref.columns.indexOf('J');
const xs=[4,6,8];
const r=xs.map(x=>[ref.geometries[x].value[j],ref.geometries[x].se[128][j]]);
const bands=xs.map(x=>{
  const q=summary('../data/z4x'+x).J;
  return [q.value,q.se256];
});
const original=[3.671,.064]; // rounded xi=4 row of bubble/README.md
const seven=[original,...r,...bands];
const data=summary('data/z4x10');
const {D,J,JD}=data;
assert.ok(Math.abs(D.value*J.value-JD.value)<1e-12);
const cov=rows('data/z4x10/covariance.tsv');
const pair=(x,y)=>cov.find(c=>c.quantity1===x && c.quantity2===y);
console.log('old samples',seven,'holdout',J.value,J.se256);
for(const [name,subset] of [['all',seven],['no rounded point',seven.slice(1)],
                           ['xi=8 only',[r[2],bands[2]]],['band only',bands]]) {
  const {mean,se,chi2,df}=reference(subset);
  const z=(J.value-mean)/Math.hypot(J.se256,se);
  const diff=JD.value-mean*D.value;
  const variance=JD.se256**2+mean**2*D.se256**2-2*mean*pair('D','JD').covariance256+
    (D.value**2+D.se256**2)*se**2;
  console.log(name,{mean,se,chi2,df,z,diff,seDiff:Math.sqrt(variance),standard:diff/Math.sqrt(variance)});
}
console.log('including xi=10',reference([...seven,[J.value,J.se256]]));
console.log('corr(D,J)',pair('D','J').correlation256,'corr(D,JD)',pair('D','JD').correlation256);
for(const k of ['se128','se256','se512']) {
  console.log(k,'projected D error at four times and five times',D[k]/2,D[k]/Math.sqrt(5));
}
console.log('separate action contrasts, in errors');
for(const row of rows('data/z4x10/splits.tsv')) if (['D','J','JD'].includes(row.quantity))
  console.log(row.split,row.quantity,row.difference/row.difference_se);
