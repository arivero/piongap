# Fixed-box neutral spectrum at unit coupling: a volume and mass sweep

This extends the [fixed-box benchmark](unit-coupling-spectrum.md) for the open one-flavour SU(3) continuum Hamiltonian, with zero exterior flux and zero baryon number, in the colour-singlet sector. The physical gauge coupling is fixed at g=1. Each row is a separate continuum box; the lattice spacing is not a parameter in these certificates.

Let e₀ and E₁ be the first two ordered eigenvalues counted with multiplicity after subtracting the free-sea energy and electric vacuum expectation. Write Δ₁=E₁−e₀. A strictly positive lower endpoint certifies a simple neutral ground state. All count columns are **lower bounds**, not exact counts. They refer to energies strictly below e₀+7.4 and include multiplicities.

| L | quark mass m | lower bound on e₀ | lower bound on Δ₁ | upper bound on Δ₁ | levels including ground | positive excitations |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2 | -0.081 | 2.248 | 4.582 | 20 | 19 |
| 4 | 1/4 | -1.011 | not certified | 2.062 | 27 | not certified |
| 5 | 2 | -0.121 | 1.844 | 4.622 | 28 | 27 |
| 5 | 1/4 | -1.569 | not certified | 2.570 | 32 | not certified |
| 6 | 2 | -0.169 | 1.466 | 4.670 | 33 | 32 |
| 6 | 1/4 | -2.085 | not certified | 3.036 | 33 | not certified |
| 7 | 2 | -0.227 | 1.102 | 4.728 | 41 | 40 |
| 7 | 1/4 | -2.576 | not certified | 3.477 | 35 | not certified |
| 8 | 2 | −0.432 | 0.585 | 6.565 | 42 | 41 |
| 8 | 1/4 | -3.053 | not certified | 3.954 | 31 | not certified |
| 9 | 2 | -0.355 | 0.537 | 4.806 | 46 | 45 |
| 9 | 1/4 | -3.525 | not certified | 4.376 | 28 | not certified |
| 10 | 2 | -0.488 | 0.164 | 4.939 | 49 | 48 |
| 10 | 1/4 | -3.999 | not certified | 4.850 | 25 | not certified |

The L=8, m=2 row is the earlier certificate and is not included in the verifier below. At m=2, all six new boxes give a positive lower bound. At m=1/4 the same certificates give upper bounds on Δ₁ and lower counts including the ground space; they do not prove simplicity or that Δ₁ is zero. In the box L=4 the light-mass upper bound 2.062 is already below the heavy-mass lower bound 2.248. Neither the variation of these bounds with L nor the separate finite-box gap statements establish a thermodynamic phase. Source coverage is untested here.

## How to verify

1. **Lower absolute energy for the second level.** With free excitation energy expectation e, set h=Le/π, v=1+2e/m, c=1/2, q=0.510. Use the same one-sided ultraviolet bound B(e) as in the benchmark, with prefactor 8L/π². Here d is sharpened by directly summing 4(1−c_s) for the lowest 1024 spinor shells to bound the squared Hilbert–Schmidt norm of U−I; the remaining sum is bounded by μ²/(2·1024), where μ=mL/π. Then d≥√2‖U−I‖_HS. As B(e)/e is nonincreasing, on the orthogonal complement of the free sea the nonlinear estimate gives E₁≥e_f−B(e_f)−c_M, e_f=2√(m²+(π/(2L))²). Use e₀≤0. For the two largest heavy boxes, the best M for this bound differs from the M used for the vacuum.
2. **Interacting vacuum lower bound.** The function B(e) is concave, as its nonconstant terms are positive multiples of square roots of affine or quadratic functions with nonpositive second derivative. Use a tangent B(e)≤δ+(1−α)e rounded outward. At vacuum test z the rank-one retained-current projection in the benchmark gives Schur margin at least −δ−z−Z₁²/(αe_f−c_M−δ−z)−Z₂²/(2αe_f−c_M−δ−z). The denominators and margin are strictly positive in every row. Here Z₁ bounds the one-pair norm and Z₂² the squared two-pair norm. The scalar c_M and these norms are separately bounded using the shell stencil, 2^30 spinors, 2^40 weights, and the same high-shell pair tail μ²k²/(3Q³) for the scalar orbital block. The one-pair finite grid error is less than 0.000002 in orbital norm for the listed L,Q, including weights. Its remaining high-shell error uses the outward harmonic sum. These calculations are only on the free sea and its current images.
3. **Upper trial calculations.** The trial space consists of the free sea and R×R free particle–hole singlets. The pair block uses (F sign(h) F)_{++}⊗I−I⊗(F sign(h) F)_{--}^T−2F_{++}⊗F_{--}^T with the color factor from the benchmark. The vacuum-to-pair block is √3 C_F times the weighted off-diagonal block of F sign(h) F. The retained current cutoff for the trial matrix is 128 in every row. The same trial estimate gives tail ≤L C_F μ/(π²·128²) for all listed masses and lengths (maximum <0.00053). With η=7/2^30 for a one-body F grid approximation, two-factor errors are bounded by (2+η)η; the vacuum-to-pair Hilbert–Schmidt version costs at most √R times the orbital operator error. Weight errors, free diagonals and final entry rounding add less than 0.00001 in all. A uniform **0.001** operator-norm allowance covers the entire comparison. Negative inertia at z=e₀_lower+7.4−0.001 gives the levels column. Inertia at the separate trial energy t is at least two; hence Δ₁<t+0.001−e₀_lower. Every count uses exact division and nonzero leading minors in fraction-free symmetric elimination.

## Reproduction (BigInt JavaScript)

Copy the block to a standalone JavaScript file. The cutoffs and tangent points are data, not fit parameters in the Hamiltonian. This verifier checks the selected intervals and the two exact inertias per row; finding better trial or cutoff parameters is separate.

```js
const { mat, inertia } = (() => {
const S=10n**18n,pl=3141592653589793238n,ph=pl+1n,P=2n**30n,W=2n**40n,D=10n**10n;
function isqrt(x){if(x<2n)return x;let r=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let u=(r+x/r)>>1n;if(u>=r)return r;r=u;}}
function mat(R,M,L,m4){const N=R*R+1, B=Array.from({length:N},()=>Array(N).fill(0n)),c=[],b=[],en=[];
const den=3n*P**5n*W,sq3=isqrt(3n*P*P);
const ci=(i,j)=>1+i*R+j;
for(let i=0;i<R+M;i++){const j=BigInt(2*i+1),vlo=pl*j,vhi=ph*j,m=2n*BigInt(L*m4)*S/4n;const rl=isqrt(vlo*vlo+m*m),rh=isqrt(vhi*vhi+m*m)+1n;
c.push(isqrt(P*P*(rh+vlo)/(2n*rh))); b.push(isqrt(P*P*(rl-vhi)/(2n*rl)));en.push(rl/BigInt(2*L));}
for(let k=1;k<=M;k++){
 const wt=BigInt(L)*W*S*S/(ph*ph*BigInt(k*k));
 function neigh(i){const r=[[i+k,0]];if(i>=k)r.push([i-k,0]);else r.push([k-1-i,1]);return r;}
 function f(i,j,x){return x?[-c[i]*b[j]-b[i]*c[j],c[i]*c[j]-b[i]*b[j],c[i]*c[j]-b[i]*b[j],c[i]*b[j]+b[i]*c[j]]:[c[i]*c[j]+b[i]*b[j],c[i]*b[j]-b[i]*c[j],b[i]*c[j]-c[i]*b[j],c[i]*c[j]+b[i]*b[j]];}
 for(let i=0;i<R;i++)for(const[j,x]of neigh(i)){
  const [a,u,v,d]=f(i,j,x);
  for(const[l,y]of neigh(j)) if(l<R){
   const [aa,uu,vv,dd]=f(j,l,y);
   const p=(a*aa-u*vv)*wt*P,q=(v*uu-d*dd)*wt*P,r=(a*uu-u*dd)*wt*sq3;
   B[0][ci(i,l)]+=r;B[ci(i,l)][0]+=r;
   for(let z=0;z<R;z++){B[ci(i,z)][ci(l,z)]+=p;B[ci(z,i)][ci(z,l)]-=q;}
  }
  if(j<R)for(let t=0;t<R;t++)for(const[z,y]of neigh(t))if(z<R){const q=f(t,z,y)[3];B[ci(i,t)][ci(j,z)]-=2n*a*q*wt*P;}
 }
}
for(let i=0;i<N;i++)for(let j=0;j<N;j++){B[i][j]=B[i][j]*D/den; if(i===j&&i>0){const s=Math.floor((i-1)/R),t=(i-1)%R; B[i][i]+=en[s]*D/S+en[t]*D/S;}}
return B;
}
function inertia(B,z){const N=B.length,A=B.map((row,i)=>row.map((x,j)=>i===j?x-z:x));let prev=1n,sgn='+',neg=0;let signs='';
for(let k=0;k<N;k++){const p=A[k][k];if(p===0n)throw Error('Zero');const s=p>0n?'+':'-';signs+=s;neg+=+(s!==sgn);sgn=s;
for(let i=k+1;i<N;i++)for(let j=i;j<N;j++){const v=p*A[i][j]-A[k][i]*A[k][j];const q=v/prev;if(v!==q*prev)throw Error('inexact');A[i][j]=q;}prev=p;}
return {neg,signs};}
return {mat,inertia,D};
})();
const { envelope } = (() => {

const S=10n**18n,pl=3141592653589793238n,ph=pl+1n,P=2n**30n,W=2n**40n;
const ceil=(a,b)=>(a+b-1n)/b;
function isqrt(x){if(x<2n)return x;let r=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let u=(r+x/r)>>1n;if(u>=r)return r;r=u;}}
function envelope(L,m4,M,Q){
 const c=[],b=[],sum=new Map(),bigL=BigInt(L),Qb=BigInt(Q),m2=BigInt(L*m4)*S/2n;
 const compDen=2n*P*P,n=Q+M,eta=ceil(7n*S,P),sqrtQ=isqrt(Qb*S*S)+1n;
 let c1=0n,c2=0n;
 const add=(i,j,z)=>{const a=i*n+j;sum.set(a,(sum.get(a)??0n)+z);};
 const mu=ceil(m2*S,2n*pl), mu2=ceil(mu*mu,S);
 for(let i=0;i<n;i++){const j=BigInt(2*i+1),vlo=pl*j,vhi=ph*j;
  const rl=isqrt(vlo*vlo+m2*m2),rh=isqrt(vhi*vhi+m2*m2)+1n;
  const a=isqrt(P*P*(rh+vlo)/(2n*rh)), z=isqrt(P*P*(rl-vhi)/(2n*rl));
  if(isqrt(ceil(P*P*(rl+vhi),2n*rl))+1n-a>2n||isqrt(ceil(P*P*(rh-vlo),2n*rh))+1n-z>2n)throw Error('Spinor interval');
  c.push(a);b.push(z);
 }
 for(let k=1;k<=M;k++){
  const kb=BigInt(k), wl=bigL*W*S*S/(ph*ph*kb*kb),wu=ceil(bigL*W*S*S,pl*pl*kb*kb);
  function neigh(i){const r=[[i+k,0]];if(i>=k)r.push([i-k,0]);else r.push([k-1-i,1]);return r;}
  let ss=0n;
  for(let i=0;i<Q;i++)for(const[j,x]of neigh(i))if(j<Q){
   const d=x?c[i]*c[j]-b[i]*b[j]:c[i]*b[j]-b[i]*c[j];ss+=d*d;
   const wd=wl*d;
   for(const[l,y]of neigh(i))add(l,j,wd*(y?-(c[l]*b[i]+b[l]*c[i]):c[l]*c[i]+b[l]*b[i]));
   for(const[l,y]of neigh(j))add(i,l,-wd*(y?(c[j]*b[l]+b[j]*c[l]):c[j]*c[l]+b[j]*b[l]));
  }
  const ct=ceil((isqrt(ss)+1n)*S,compDen)+ceil(eta*sqrtQ,S);
  const cSq=ceil(ct*ct,S)+ceil(mu2*kb*kb,3n*Qb**3n);
  c1+=ceil(4n*wu*cSq,W);
  c2+=ceil(8n*wu*wu*cSq*cSq,W*W*S);
 }
 let ns=0n;for(const x of sum.values())ns+=x*x;
 const orbital=ceil((isqrt(ns)+1n)*S,4n*P**4n*W);
 return {c1:Number(c1)/1e18,c2:Number(c2)/1e18,orbital:Number(orbital)/1e18};
}
return {envelope};

})();
const { dBound } = (() => {

const S=10n**18n,pl=3141592653589793238n,ph=pl+1n,P=2n**30n;
const ceil=(a,b)=>(a+b-1n)/b;
function isqrt(x){if(x<2n)return x;let r=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let u=(r+x/r)>>1n;if(u>=r)return r;r=u;}}
function dBound(L,m4,Q=1024){
 const m2=BigInt(L*m4)*S/2n;
 let ds=0n;for(let i=0;i<Q;i++){const j=BigInt(2*i+1),vlo=pl*j,vhi=ph*j,r=isqrt(vhi*vhi+m2*m2)+1n;
 const c=isqrt(P*P*(r+vlo)/(2n*r));ds+=4n*(P-c);}
 const mu=ceil(m2*S,2n*pl),u2=ceil(ds*S,P)+ceil(mu*mu,2n*BigInt(Q)*S);
 const d=isqrt(2n*u2*S)+1n;
 return Number(d)/1e18;
}
return {dBound};

})();
const { verify } = (() => {

const S=10n**18n;
function isqrt(x){if(x<2n)return x;let r=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let u=(r+x/r)>>1n;if(u>=r)return r;r=u;}}
function lo(a,b){if(b<0n)return lo(-a,-b);return a>=0n?a/b:(a-b+1n)/b;}
const hi=(a,b)=>-lo(-a,b);
function dec(x){const s=String(x);if(!/^-?\d+(\.\d+)?$/.test(s))throw Error(s);const [a,b='']=s.replace(/^-/, '').split('.');return (s[0]==='-'?-1n:1n)*(BigInt(a)*S+BigInt(b.padEnd(18,'0'))) }
const I=x=>[dec(x),dec(x)], pi=[3141592653589793238n,3141592653589793239n];
const cmp=(x,y)=>x<y?-1:x>y?1:0;
const A=(x,y)=>[x[0]+y[0],x[1]+y[1]], D=(x,y)=>[x[0]-y[1],x[1]-y[0]];
function M(x,y){const z=x.flatMap(a=>y.map(b=>a*b)).sort(cmp);return [lo(z[0],S),hi(z[3],S)];}
function V(x,y){if(y[0]<=0n&&y[1]>=0n)throw Error('division across zero');const a=x.flatMap(e=>y.map(f=>lo(S*e,f))).sort(cmp),b=x.flatMap(e=>y.map(f=>hi(S*e,f))).sort(cmp);return [a[0],b[3]];}
function R(x){if(x[0]<0n)throw Error('negative square root');return [isqrt(S*x[0]),isqrt(S*x[1])+1n];}
const sq=x=>M(x,x),add=(...xs)=>xs.reduce(A,I(0)),mul=(...xs)=>xs.reduce(M,I(1));
function tail(p){
 const l=I(p.L), m=I(p.m4/4), k=I(p.M), w=V(l,sq(pi)), h=V(l,pi),c=I(.5),q=I(.510),d=I(p.d.toFixed(5)),f=M(I(8),w),v=V(I(2),m);
 const a=V(sq(h),sq(sq(k))),b=V(h,M(I(2),sq(k))),U=mul(f,c,I(.5));
 const C=V(mul(f,I(2),d,R(V(M(c,h),I(3)))),mul(k,R(k)));
 const J=V(mul(f,I(2),q,d),k),H=V(mul(f,I(.5),sq(d)),k);
 function evaluate(x){
  const rr=R(add(M(a,sq(x)),M(b,x))),ss=R(add(M(v,sq(x)),x)),tt=R(add(I(1),M(v,x)));
  return [add(mul(U,rr),mul(C,ss),mul(J,tt),H),add(V(M(U,add(mul(I(2),a,x),b)),M(I(2),rr)),V(M(C,add(mul(I(2),v,x),I(1))),M(I(2),ss)),V(M(J,v),M(I(2),tt)))];
 }
 const E=M(I(2),R(add(sq(m),sq(V(pi,M(I(2),l))))));
 return {E,evaluate};
}
function verify(vac,ex){
 const edge=tail(ex),b=edge.evaluate(edge.E)[0];
 const lower=D(D(edge.E,b),I(ex.c1.toFixed(5)));
 if(lower[0]<dec(ex.e1lo.toFixed(3)))throw Error('first level');
 const {E,evaluate}=tail(vac), x=I(vac.tBest);
 const [val,der]=evaluate(x), delta=I(vac.delta.toFixed(4)), alpha=I(vac.alpha.toFixed(4)), z=I(vac.vac.toFixed(3));
 if(D(I(1),alpha)[0]<der[1]||delta[0]<D(val,M(x,der))[1])throw Error('bad tangent');
 const beta=add(I(vac.c1.toFixed(5)),delta,z);
 const b1=D(M(alpha,E),beta),b2=D(mul(I(2),alpha,E),beta);
 if(b1[0]<=0n)throw Error('bad vacuum floor');
 const loss=add(V(sq(I(vac.z1.toFixed(5))),b1),V(I(vac.z2.toFixed(5)),b2));
 const margin=D(D(I(0),add(delta,z)),loss);
 // Independently bound Z_one, using an outward harmonic sum instead of logs.
 let H=I(0);for(let i=1;i<=vac.M;i++)H=A(H,V(I(1),I(i)));
 const q=I(vac.Q),l=I(vac.L),m=I(vac.m4/4), mu=V(M(m,l),pi),w=V(l,sq(pi)),F=V(I(4),I(3));
 const zk=add(mul(R(I(3)),F,A(I(vac.orbital.toFixed(15)),I(.000002000000002))),V(mul(I(2),F,mu,w,H),M(q,R(q))));
 if(zk[1]>dec(vac.z1.toFixed(5))||margin[0]<=0n)throw Error('vacuum norm or Schur');
 return {margin:Number(margin[0])/1e18, E1:Number(lower[0])/1e18};
}
return {verify};

})();
const rows = [
{"p":{"L":4,"m4":8,"M":256,"Q":512,"d":2.31964,"c1":1.71395,"vac":-0.081,"z1":0.17213,"z2":0.01782,"alpha":0.9794,"delta":0.0649,"tBest":0.125,"e1lo":2.248},"e":{"L":4,"m4":8,"M":256,"Q":512,"d":2.31964,"c1":1.71395,"vac":-0.081,"z1":0.17213,"z2":0.01782,"alpha":0.9794,"delta":0.0649,"tBest":0.125,"e1lo":2.248},"R":8,"z":7.318,"t":4.5,"n":20,"tn":2},
{"p":{"L":4,"m4":1,"M":32,"Q":512,"d":0.64215,"c1":1.52106,"vac":-1.011,"z1":0.34761,"z2":0.09522,"alpha":0.8713,"delta":0.1434,"tBest":1,"e1lo":-0.854},"e":{"L":4,"m4":1,"M":32,"Q":512,"d":0.64215,"c1":1.52106,"vac":-1.011,"z1":0.34761,"z2":0.09522,"alpha":0.8713,"delta":0.1434,"tBest":1,"e1lo":-0.854},"R":8,"z":6.388,"t":1.05,"n":27,"tn":2},
{"p":{"L":5,"m4":8,"M":256,"Q":512,"d":2.59752,"c1":2.03734,"vac":-0.121,"z1":0.19472,"z2":0.02242,"alpha":0.9708,"delta":0.0966,"tBest":0.125,"e1lo":1.844},"e":{"L":5,"m4":8,"M":256,"Q":512,"d":2.59752,"c1":2.03734,"vac":-0.121,"z1":0.19472,"z2":0.02242,"alpha":0.9708,"delta":0.0966,"tBest":0.125,"e1lo":1.844},"R":8,"z":7.278,"t":4.5,"n":28,"tn":2},
{"p":{"L":5,"m4":1,"M":32,"Q":512,"d":0.76922,"c1":1.84328,"vac":-1.569,"z1":0.42093,"z2":0.13093,"alpha":0.803,"delta":0.2202,"tBest":1,"e1lo":-1.418},"e":{"L":5,"m4":1,"M":32,"Q":512,"d":0.76922,"c1":1.84328,"vac":-1.569,"z1":0.42093,"z2":0.13093,"alpha":0.803,"delta":0.2202,"tBest":1,"e1lo":-1.418},"R":8,"z":5.83,"t":1,"n":32,"tn":2},
{"p":{"L":6,"m4":8,"M":256,"Q":512,"d":2.84785,"c1":2.34041,"vac":-0.169,"z1":0.21527,"z2":0.02697,"alpha":0.961,"delta":0.1338,"tBest":0.125,"e1lo":1.466},"e":{"L":6,"m4":8,"M":256,"Q":512,"d":2.84785,"c1":2.34041,"vac":-0.169,"z1":0.21527,"z2":0.02697,"alpha":0.961,"delta":0.1338,"tBest":0.125,"e1lo":1.466},"R":8,"z":7.23,"t":4.5,"n":33,"tn":2},
{"p":{"L":6,"m4":1,"M":32,"Q":512,"d":0.88286,"c1":2.14504,"vac":-2.085,"z1":0.48668,"z2":0.16658,"alpha":0.6526,"delta":0.2603,"tBest":0.5,"e1lo":-1.928},"e":{"L":6,"m4":1,"M":32,"Q":512,"d":0.88286,"c1":2.14504,"vac":-2.085,"z1":0.48668,"z2":0.16658,"alpha":0.6526,"delta":0.2603,"tBest":0.5,"e1lo":-1.928},"R":8,"z":5.314,"t":0.95,"n":33,"tn":2},
{"p":{"L":7,"m4":8,"M":256,"Q":512,"d":3.07759,"c1":2.62661,"vac":-0.227,"z1":0.23436,"z2":0.03149,"alpha":0.9502,"delta":0.1766,"tBest":0.125,"e1lo":1.102},"e":{"L":7,"m4":8,"M":256,"Q":512,"d":3.07759,"c1":2.62661,"vac":-0.227,"z1":0.23436,"z2":0.03149,"alpha":0.9502,"delta":0.1766,"tBest":0.125,"e1lo":1.102},"R":10,"z":7.172,"t":4.5,"n":41,"tn":2},
{"p":{"L":7,"m4":1,"M":32,"Q":512,"d":0.98491,"c1":2.42974,"vac":-2.576,"z1":0.54569,"z2":0.20186,"alpha":0.541,"delta":0.3475,"tBest":0.5,"e1lo":-2.41},"e":{"L":7,"m4":1,"M":32,"Q":512,"d":0.98491,"c1":2.42974,"vac":-2.576,"z1":0.54569,"z2":0.20186,"alpha":0.541,"delta":0.3475,"tBest":0.5,"e1lo":-2.41},"R":10,"z":4.823,"t":0.9,"n":35,"tn":2},
{"p":{"L":8,"m4":1,"M":32,"Q":512,"d":1.07724,"c1":2.70014,"vac":-3.053,"z1":0.59914,"z2":0.23681,"alpha":0.418,"delta":0.4445,"tBest":0.5,"e1lo":-2.876},"e":{"L":8,"m4":1,"M":32,"Q":512,"d":1.07724,"c1":2.70014,"vac":-3.053,"z1":0.59914,"z2":0.23681,"alpha":0.418,"delta":0.4445,"tBest":0.5,"e1lo":-2.876},"R":10,"z":4.346,"t":0.9,"n":31,"tn":2},
{"p":{"L":9,"m4":8,"M":320,"Q":640,"d":3.49159,"c1":3.36002,"vac":-0.355,"z1":0.2675,"z2":0.04073,"alpha":0.9549,"delta":0.2261,"tBest":0.5,"e1lo":0.293},"e":{"L":9,"m4":8,"M":128,"Q":512,"d":3.49159,"c1":2.5321,"vac":-0.642,"z1":0.26767,"z2":0.03882,"alpha":0.8595,"delta":0.5614,"tBest":0.25,"e1lo":0.537},"R":10,"z":7.044,"t":4.45,"n":46,"tn":2},
{"p":{"L":9,"m4":1,"M":32,"Q":512,"d":1.16156,"c1":2.9583,"vac":-3.525,"z1":0.6482,"z2":0.27153,"alpha":0.2842,"delta":0.5505,"tBest":0.5,"e1lo":-3.334},"e":{"L":9,"m4":1,"M":32,"Q":512,"d":1.16156,"c1":2.9583,"vac":-3.525,"z1":0.6482,"z2":0.27153,"alpha":0.2842,"delta":0.5505,"tBest":0.5,"e1lo":-3.334},"R":10,"z":3.874,"t":0.85,"n":28,"tn":2},
{"p":{"L":10,"m4":8,"M":320,"Q":640,"d":3.68105,"c1":3.6304,"vac":-0.488,"z1":0.28346,"z2":0.04521,"alpha":0.9543,"delta":0.2792,"tBest":1,"e1lo":-0.053},"e":{"L":10,"m4":8,"M":128,"Q":512,"d":3.68105,"c1":2.71171,"vac":-0.796,"z1":0.28362,"z2":0.04285,"alpha":0.8541,"delta":0.6875,"tBest":0.5,"e1lo":0.164},"R":12,"z":6.911,"t":4.45,"n":49,"tn":2},
{"p":{"L":10,"m4":1,"M":32,"Q":512,"d":1.23929,"c1":3.20574,"vac":-3.999,"z1":0.69379,"z2":0.30605,"alpha":0.1403,"delta":0.6651,"tBest":0.5,"e1lo":-3.786},"e":{"L":10,"m4":1,"M":32,"Q":512,"d":1.23929,"c1":3.20574,"vac":-3.999,"z1":0.69379,"z2":0.30605,"alpha":0.1403,"delta":0.6651,"tBest":0.5,"e1lo":-3.786},"R":12,"z":3.4,"t":0.85,"n":25,"tn":2}
];
for (const row of rows) {
  const { p, e, R, z, t, n, tn } = row;
  for (const q of [p, e]) {
    const y = envelope(q.L, q.m4, q.M, q.Q);
    if (!(q.c1 > y.c1 + 1e-12 && q.z2 > y.c2 + 1e-12
          && q.d > dBound(q.L, q.m4) + 1e-12)) throw Error('outward bounds');
    q.orbital = y.orbital;
  }
  const check = verify(p,e);
  const a = mat(R,128,p.L,p.m4);
  for (let i=0;i<a.length;i++) for (let j=0;j<a.length;j++)
    if (a[i][j]!==a[j][i]) throw Error('matrix is not symmetric');
  const band = inertia(a, BigInt(Math.round(1000*z))*10000000n);
  const upper = inertia(a, BigInt(Math.round(1000*t))*10000000n);
  if (band.neg!==n || upper.neg!==tn || tn<2) throw Error('inertia mismatch');
  console.log(p.L,p.m4/4,check,n,upper.neg);
}
```
