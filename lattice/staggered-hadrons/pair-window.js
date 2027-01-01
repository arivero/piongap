// Finite meshes only. All real intervals are closed with integer endpoints
// in units of 2^-384. No floating-point eigenvector or matrix is used.
'use strict';
const assert = require('node:assert/strict');
const S=1n<<384n;
function floor(a,b) { // b>0
  return a>=0n ? a/b : (a-b+1n)/b;
}
function root(x) {
  assert.ok(x>=0n);
  if(x<=1n) return x;
  let a=1n<<BigInt((x.toString(2).length+1)>>1);
  while(true) {
    const b=(a+x/a)/2n;
    if(b>=a) return a;
    a=b;
  }
}
function I(n,d=1) {
  const x=BigInt(n)*S,y=BigInt(d);
  return [floor(x,y),-floor(-x,y)];
}
const zero=I(0), plus=([a,b],[c,d])=>[a+c,b+d], neg=([a,b])=>[-b,-a];
const sub=(x,y)=>plus(x,neg(y));
function mul([a,b],[c,d]) {
  const l=a*c,r=a*d,s=b*c,t=b*d;
  const min=(x,y)=>x<y?x:y, max=(x,y)=>x>y?x:y;
  return [floor(min(min(l,r),min(s,t)),S),-floor(-max(max(l,r),max(s,t)),S)];
}
function inv([a,b]) {
  if(b<0n) return neg(inv([-b,-a]));
  assert.ok(a>0n,'interval divisor includes zero');
  return [floor(S*S,b),-floor(-S*S,a)];
}
const sqrt=([a,b])=>[root(S*a),root(S*b)+1n];
const sq=a=>mul(a,a);
function sum(n,f) {
  let r=zero;
  for(let i=0;i<n;++i) r=plus(r,f(i));
  return r;
}
function mat(n,m,f=()=>zero) {
  return Array.from({length:n},(_,i)=>Array.from({length:m},(_,j)=>f(i,j)));
}
// Machin identity and alternating series through term k=95.
function atanRecip(d) {
  const a=inv(I(d)),aa=sq(a);
  let u=a,out=zero;
  for(let k=0;k<96;k++) {
    out=plus(out,mul(u,I(1,2*k+1)));
    u=neg(mul(u,aa));
  }
  return plus(out,[0n,mul(u,I(1,193))[1]]);
}
const pi=sub(mul(I(16),atanRecip(5)),mul(I(4),atanRecip(239)));
// sin(n*pi/d), reduce to [0,pi/2]. Include the first omitted term.
function sinPi(n,d) {
  n%=2*d;
  if(n>d) return neg(sinPi(n-d,d));
  if(2*n>d) return sinPi(d-n,d);
  if(!n) return zero;
  const x=mul(pi,I(n,d)), xx=sq(x);
  let u=x,out=zero;
  for(let k=0;k<59;k++) {
    out=plus(out,u);
    u=neg(mul(mul(u,xx),I(1,(2*k+2)*(2*k+3))));
  }
  return plus(out,[u[0],0n]);
}
function inertia(h,t) {
  const a=h.map((r,i)=>r.map((v,j)=>i===j?sub(v,t):v));
  let count=0;
  for(let i=0;i<a.length;i++) {
    // Symmetric diagonal pivoting. The upper triangle stores the entire matrix.
    const distance=([l,h])=>l>0n?l:(h<0n?-h:0n);
    let pivot=i;
    for(let j=i+1;j<a.length;++j)
      if(distance(a[j][j])>distance(a[pivot][pivot])) pivot=j;
    if(pivot!==i) {
      [a[i][i],a[pivot][pivot]]=[a[pivot][pivot],a[i][i]];
      for(let j=i+1;j<a.length;++j) if(j!==pivot) {
        const x=Math.min(pivot,j), y=Math.max(pivot,j);
        [a[i][j],a[x][y]]=[a[x][y],a[i][j]];
      }
    }
    const invPivot=inv(a[i][i]);
    if(invPivot[1]<0n) count++;
    for(let j=i+1;j<a.length;++j) {
      const ratio=mul(a[i][j],invPivot);
      for(let k=j;k<a.length;++k) a[j][k]=sub(a[j][k],mul(ratio,a[i][k]));
    }
  }
  return count;
}
function verify(N, expected) {
  const m=N/2,n=1+m*m,K=I(4,N), CF=I(4,3);
  const orbit=mat(N,N), energy=[], wave=sqrt(I(4,N+1));
  for(let j=1;j<=m;j++) {
    const k=mul(I(N,8),sinPi(N+1-2*j,2*(N+1)));
    const e=sqrt(plus(I(4),sq(k)));
    const c=sqrt(mul(plus(e,I(2)),inv(mul(I(2),e))));
    const s=mul(k,inv(mul(I(2),mul(e,c))));
    energy.push(e);
    for(let x=0;x<N;x++) {
      const v=mul(wave,sinPi(j*(x+1),N+1));
      orbit[x][j-1]=mul(v,x%2?neg(s):c);
      orbit[x][j-1+m]=mul(v,x%2?c:s);
    }
  }
  const p=mat(N,N),h=mat(n,n), cuts=[];
  let c=zero;
  for(let cut=0;cut<N-1;cut++) {
    for(let i=0;i<N;i++)for(let j=0;j<N;j++)
      p[i][j]=plus(p[i][j],mul(orbit[cut][i],orbit[cut][j]));
    const a=mat(N,N,(i,j)=>sum(N,l=>{
      const v=mul(p[i][l],p[l][j]);
      return l<m?neg(v):v;
    }));
    cuts.push(mat(m,m,(i,j)=>p[i+m][j]));
    for(let i=0;i<m;i++)for(let j=0;j<m;j++) {
      c=plus(c,mul(mul(I(4),K),sq(p[m+i][j])));
      const u=i*m+j+1;
      h[0][u]=plus(h[0][u],mul(mul(sqrt(I(3)),mul(CF,K)),a[m+i][j]));
      for(let k=0;k<m;k++)for(let l=0;l<m;l++) {
        const v=k*m+l+1;
        if(v<u)continue;
        let x=neg(mul(I(2),mul(p[m+i][m+k],p[l][j])));
        if(j===l)x=plus(x,a[m+i][m+k]);
        if(i===k)x=sub(x,a[l][j]);
        h[u][v]=plus(h[u][v],mul(mul(CF,K),x));
      }
    }
  }
  for(let i=0;i<m;i++)for(let j=0;j<m;j++) {
    const u=i*m+j+1;
    h[u][u]=plus(h[u][u],plus(energy[i],energy[j]));
  }
  const z1=sum(n-1,i=>sq(h[0][i+1]));
  const z2=mul(mul(I(8),sq(K)),sum(N-1,l=>sum(N-1,k=>
    sq(sum(m,i=>sum(m,j=>mul(cuts[k][i][j],cuts[l][i][j])))))));
  assert.ok(c[1]<I(1)[0]);
  if (N===14) upper14(orbit,c,energy);
  const loss=plus(mul(z1,inv(sub(I(4),c))),mul(z2,inv(sub(I(8),c))));
  assert.ok(loss[1]<I(6,100)[0]);
  const levels=inertia(h,I(731,100));
  assert.equal(levels-1,expected);
  // Only for display. Every decision above uses the integer intervals.
  const up=x=>Number(-floor(-x[1]*100000n,S))/1e5;
  console.log(N,'c <=',up(c),'loss <=',up(loss),'negative pivots',levels,
              'excitations >=',levels-1,'one-link deficit >=',levels-1-2*(N-1));
}
// An upper count using one colour-singlet direction on the free-pair block.
function upper14(orbit,c,energy) {
  const N=14,m=7, states=1<<N;
  assert.ok(c[1]<I(1,2)[0]); // interacting threshold < 7.9 above the free sea
  const det=[I(1)], dist=[], moved=Array(N).fill(zero), sea=Array(N).fill(zero);
  const abs=([a,b])=>[0n,-a>b?-a:b];
  for(let mask=1;mask<states;mask++) {
    let count=0, bad=0;
    for(let i=0;i<N;i++) {
      count+=(mask>>i)&1;
      if(i<N-1 && count!==1+(i>>1)) bad++;
    }
    if(count>m) continue;
    let val=zero,r=0;
    for(let i=0;i<N;i++)if(mask&(1<<i)) {
      const term=mul(orbit[i][count-1],det[mask^(1<<i)]);
      val=(r++ + count-1)%2?sub(val,term):plus(val,term);
    }
    det[mask]=val;
    if(count===m) {
      dist.push(mask);
      sea[bad]=plus(sea[bad],sq(val));
      if((mask&1) && !(mask>>(N-1))) moved[bad]=plus(moved[bad],sq(val));
    }
  }
  assert.equal(dist.length,3432);
  const total=sea.reduce(plus), norm=moved.reduce(plus);
  assert.ok(total[0]<=S && S<=total[1]);
  const overlap=dist.reduce((s,j)=> ((j&1) && !(j>>(N-1)))?
    plus(s,abs(mul(det[j],det[j^1^(1<<(N-1))]))):s,zero);
  const direct=sum(N,i=>sum(N,j=>sum(N,k=>{
    const floor=plus(I(1,10),I(8*Math.max(0,13-i-j-k),21));
    return mul(mul(mul(sea[i],sea[j]),moved[k]),inv(floor));
  })));
  const upper=plus(direct,mul(I(20),sq(overlap)));
  const lower=mul(I(1,4),sub(norm,sq(overlap)));
  assert.ok(upper[1]<lower[0]);

  // Four physical end moves, with the common identity part treated exactly.
  const actions=[[0,13],[0,11],[2,13],[12,1]];
  const center=inv(plus(I(1,10),I(8*13,21)));
  const weight=Array.from({length:14},(_,q)=>sum(N,j=>sum(N,k=>
    mul(mul(sea[j],sea[k]),sub(inv(plus(I(1,10),I(8*Math.max(0,q-j-k),21))),center)))));
  const images=actions.map(([hole,part])=>{
    const f=Array(states).fill(zero);
    for(const i of dist)if((i&(1<<hole))&&!(i&(1<<part))) f[i^(1<<hole)^(1<<part)]=det[i];
    const overlap=dist.reduce((s,j)=>plus(s,abs(mul(f[j],det[j]))),zero);
    const amp=[mul(sqrt(I(3)),sum(7,j=>mul(orbit[part][j],orbit[hole][j])))];
    const laws=[inv(I(8))];
    for(let i=0;i<7;++i)for(let j=0;j<7;++j) {
      amp.push(mul(orbit[part][7+i],orbit[hole][j]));
      laws.push(inv(sub(I(8),plus(energy[i],energy[j]))));
    }
    return {f,overlap,amp,laws};
  });
  const num=dist.map(j=>{
    let q=0,r=0;
    for(let i=0;i<N-1;++i) {
      r+=(j>>i)&1;
      if((r-1-(i>>1))%3!==0)q++;
    }
    return q;
  });
  const margin=mat(images.length,images.length,(i,j)=>{
    const a=images[i],b=images[j];
    const direct=sum(dist.length,l=>mul(weight[num[l]],abs(mul(a.f[dist[l]],b.f[dist[l]]))));
    const charge=mul(mul(I(2),sub(I(10),center)),mul(a.overlap,b.overlap));
    const lhs=sum(50,l=>mul(sub(a.laws[l],center),mul(a.amp[l],b.amp[l])));
    const penalty=plus(direct,charge);
    return i===j?sub(lhs,penalty):neg(plus(abs(lhs),penalty));
  });
  // Sum lower endpoints of diagonal minus all off-diagonal penalties.
  for (const [i,row] of margin.entries()) {
    const lo=row.reduce((s,t)=>s+t[0],0n);
    assert.ok(lo>I(13,1000)[1]);
    console.log('triality direction',i+1,'margin >=',Number(floor(lo*100000n,S))/1e5);
  }
  const show=z=>Number(z)/Number(S);
  console.log('N=14: moved norm squared >=',show(norm[0]),'absolute overlap <=',show(overlap[1]),
    'direct <=',show(direct[1]),'inverse <=',show(upper[1]),'vs >=',show(lower[0]));
}

for(const [n,b] of [[14,40],[16,48],[18,56],[20,64],[22,72],[24,78]])verify(n,b);
