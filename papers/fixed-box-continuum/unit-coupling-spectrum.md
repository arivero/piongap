# The first neutral excitation in the fixed-box continuum at unit coupling

In the open, one-flavour SU(3) continuum model at L=8, m=2, g=1 and zero baryon number, the vacuum is simple and the first excitation satisfies
$$
0.585 < E_1-e_0 < 6.565.
$$
A separate variational certificate below shows that the band below 7.4 contains at least **41 positive neutral excitations**, counted with multiplicity. This is a fixed-box statement, not an infinite-volume mass-gap result. The exact band count and the overlaps with candidate sources are not determined. The numerical ingredients are one-body interval sums and a rank-one Schur estimate, not interacting diagonalization or an extrapolation from small g.

## Lower form, absolute comparison, and simplicity

Use the Hamiltonian and notation of [the continuum paper](https://github.com/arivero/piongap/blob/6d24357d252e673a33b1a0348cf4a7b73e8b5468/papers/fixed-box-continuum/paper.md), with H_f measured from the massive free sea Ω. Set M=256, w_k=8/(π²k²), μ=16/π, and c_M=Σ_(k≤M,A) w_k||J_k^AΩ||². The retained scalar is c_M<2.8984, using the explicit orbital formula below.

The discarded current tail on a unit vector of free energy expectation e has lower bound −B(e). Put h=8e/π, v=1+e, c=1/2, d=4.288 and q=0.510. Then one admissible bound is
```
B(e) = (64/π²) [
 (c/2) sqrt(h(h/M⁴ + 1/(2M²)))
 + (2d/sqrt(3)) sqrt(c h v)/M^(3/2)
 + (2qd sqrt(v) + d²/2)/M ].
```
To obtain it, use the signed excitation frame of the free Dirac sea. Split the massive cosine current as (A+A†)/2+D, where A is the massless lowering shift by k for the same generator, and D is the normal-ordered one-body field of the matrix difference between the massive and massless shifts. Its Hilbert–Schmidt norm is at most d: with μ=mL/π the spinor rotation gives ||U−I||²_HS≤4(1−cos(π/4))R+μ²/(2R) with R=6 on orbital labels, and the two rotated factors with the color trace norm give d. Denote the free excitation grade by L_0. For a fixed color generator, [A_k,A_k†]=ck and Σ_k||A_kψ||²≤c⟨L_0⟩. This follows by diagonalizing the generator, applying Cauchy–Schwarz in color and the one-color identity Σ a_k†a_k=L_0−Q²/2. For the latter, oscillator descendants from the charge ground state are independent by the Heisenberg relations and exhaust each grade by the fermion-partition count. Here ⟨L_0⟩≤8e/π.

The massless diagonal contribution after subtracting the vacuum is nonnegative; its anomalous term is bounded in absolute value by the first displayed term using Cauchy–Schwarz and Σ_(k>M) k⁻³≤1/(2M²). In the mixed square move the massless raising action through D. The mixed vacuum scalar is exactly the central commutator term, leaving 2 Re⟨Aψ,Dψ⟩ and the normal-ordered commutator. For a Hermitian one-body K of Hilbert–Schmidt norm d_K, the field norm is bounded by d_K sqrt(2⟨n⟩+1), with n the particle-plus-hole count. Indeed the diagonal contribution is at most d_diag sqrt(⟨n⟩), and the combined pair contribution is at most d_off sqrt(⟨n⟩+1) by Schmidt decomposition and the CAR; d_diag²+d_off²=d_K². The commutator's Hermitian part has Hilbert–Schmidt norm at most 2||T^A||d. The average generator norm in the Gell-Mann basis is less than q. Use ⟨n⟩≤e/2, Σ k⁻⁴≤1/(3M³) on the tail, and Σ k⁻²≤1/M. Finally the positive D² on ψ is discarded and its vacuum cost is ≤d²/2. Each step holds on finite occupations and then in the free form domain.

In particular, B(e)≤0.352+0.073e by √e≤(1+e)/2, √(1+e)≤1+e/2, and √(e(1+e))≤√e+e. Hence H≥0.927H_f−c_M−0.352 with all retained squares dropped. A sharper estimate for the first excited level uses B(e)/e nonincreasing on e>0: for e≥4.01923, e−B(e)≥4.01923−B(4.01923), since B(4.01923)<0.5352. The free sea complement in the neutral singlet sector has free energy at least 2E_(1/2)>4.01923. The min–max principle gives E_1>4.01923−0.5352−2.8984>0.585. The vacuum trial has energy zero, so e_0≤0 and the ground state is simple.

## Lower bound on the interacting vacuum

In each retained positive square keep only its output along J_k^AΩ (zero image omitted). The weighted output map T then satisfies ||TΩ||²=c_M. Write Q=1−|Ω⟩⟨Ω| and
```
Z = QT†TΩ = Q Σ_(k≤M,A) w_k (J_k^A)² Ω = Z_one + Z_two.
```
At energy z=−0.432, put B_Q=0.927 H_f|_Q−c_M−0.352−z. It is positive. Eliminate the complement in the lower form using the Schur identity with E=T|_Q. The vacuum scalar is at least −0.352−z−||B_Q^(−1/2)Z||², since (I+E B_Q⁻¹E†)⁻¹≥I−E B_Q⁻¹E†. This cancels c_M exactly in the vacuum block. The one- and two-pair components live in orthogonal free sectors; the certified bounds below are ||Z_one||<0.253 and ||Z_two||²<0.03637. The denominators for these components are at least 0.927×4.01923−2.8984−0.352+0.432 and 0.927×8.03846−2.8984−0.352+0.432. Thus the loss is less than 0.0784, leaving a positive margin from 0.080. This gives e_0≥−0.432.

## Reproducing the one-body enclosures

In signed shells s,t, the free orbital cosine block is I/2 for |s−t|=k and σ_x/2 for s+t=k. Rotate its left and right sides by U_s† and U_t respectively, where U_s=[[c_s,b_s],[−b_s,c_s]], c_s²=(1+s/sqrt(s²+μ²))/2 and b_s²=1−c_s². Call the resulting scalar orbital matrix F_k and set C_k=F_(k,+−).

For c_M, sum
```
(8/π²) Σ_k k⁻² [
 Σ_(s+t=k) cos²((θ_s+θ_t)/2) +
 2 Σ_s sin²((θ_s−θ_(s+k))/2) ],  θ_s=atan(μ/s).
```
With Q_shell=512 and π between 3.141592653589793238 and 3.141592653589793239, outward integer square roots at scale 10^18 give a truncated upper bound 2.898328092455. For shells ≥Q_shell+1/2, the noncrossing entry is at most μk/(2s²) for s≥2k; count both high row and high column and use the convex midpoint integral of s^−4. The resulting squared high-shell HS bound per generator is μ² k²/(6Q_shell³). Its contribution to c_M is below 0.000053468658.

For Z_one, its coefficient matrix in the normalized color-singlet basis is √3 C_F Σ w_k(F_(k,++) C_k−C_k F_(k,−−)), C_F=4/3. Truncate only C_k to shells <512, keeping F factors through shell 767+1/2. Take P=2^30, W=2^40 and the lower grid values of c_s, b_s, w_k obtained using outward integer square roots, with widths ≤2/P for spinors and ≤2/W for weights. With raw spinor numerators and twice the cosine block, accumulate each entry as an integer over the common denominator 4P⁴W, then sum the squares. The finite scalar HS norm lies below 0.1065637528. To code the stencil on i,j≥0 with s=i+1/2, from i use i+k with I, and use i−k with I if i≥k, else k−1−i with σ_x. For a raw off-diagonal entry d_ij and raw upper and lower diagonal blocks f^±, add w_num d_ij f^+_(l,i) at (l,j) and subtract w_num d_ij f^-_(j,l) at (i,l). The matrix perturbation from spinor rounding is ≤7/P in operator norm for each F, giving less than 0.000002 in the weighted scalar orbital norm, including weight rounding. The omitted scalar C_k tail has norm ≤μ k/(sqrt(3) Q_shell^(3/2)); using this in both terms of the one-pair commutator and summing w_k gives an additional one-pair norm below 0.00623 in singlet units.

For two pairs, the crossing entries of C_k are symmetric and noncrossing ones antisymmetric on the shell labels. An overlap between supports at distinct k can only be between these two types, so the scalar C_k are pairwise Hilbert–Schmidt orthogonal. The color tensors T^A are likewise orthogonal. The product map from ordered coefficients to two-particle/two-hole creation has norm at most 2. Consequently ||Z_two||²≤8Σ_k w_k²||C_k||_HS⁴. Compute each grid HS norm from the same raw C entries before the F multiplications; round its square root up and add sqrt(512)·7/P and 0.00026k to cover the spinor error and omitted shells. With upper grid weights this yields <0.03637.

## Variational upper bound

On span{Ω,Φ}, Φ the first free singlet pair, the diagonal entries are 0 and d_Φ. The latter is 2E_(1/2) plus the coefficient bracket of (15)–(16) of the pinned paper, hence d_Φ<6.131257. This is the exact expectation at g=1 by linearity in g², not a perturbative eigenvalue prediction. For the off-diagonal same-shell entry, the one-pair formula gives, up to phase,
```
√3 C_F (8/π²) [ μ/(4 sqrt(μ²+1/4)) ] 
 × Σ_k [f(k+1/2)−f(k−1/2)]/k,  f(x)=(μ²+x²)^(-1/2).
```
The difference is of constant sign and telescopes when 1/k is replaced by 1. Its modulus is <0.092. Therefore λ_max≤d_Φ+|v|²/d_Φ<6.133. Min–max and the vacuum lower test prove the claimed upper gap <6.565.

The next test is an independent count and a source Gram on the interacting band. No claim is made here about either saturation of the band or infinite-volume behavior.

## A certified lower count: at least 41 excitations below 7.4

Use the vacuum and the first R² neutral particle–hole singlets (one particle and one hole independently in the first R shells). Compute the products below before truncating external shell indices. For the scalar orbital matrix F_k of the cosine, put K_k=F_k sign(h) F_k, P_k=(F_k)_{++} and Q_k=(F_k)_{--}. The sea-subtracted interaction pair block is exactly
```
C_F Σ_k w_k [(K_k)_{++} ⊗ I − I ⊗ (K_k)_{--}^T − 2 P_k ⊗ Q_k^T].
```
The number-preserving current acts on a hole with minus the transpose; its self-squares combine with the Pauli-blocking subtractions to give the sign(h) blocks. The color pair annihilator kills a single-pair singlet (tr T^A=0). The vacuum-to-pair column is √3 C_F Σ w_k (K_k)_{+−}, and the vacuum diagonal is zero. Add the free pair energies E_s+E_t before applying min–max.

Retain k≤128 and put R=13. The full trial space has at most two free excitations, all in shells <R. For k>128≥2R the low-to-low one-body block vanishes; high-to-high squares cancel the sea scalar and two low/high crossings leave the normal-ordered compression of F_k sign(h_high) F_k. The two high windows reached by ±k are disjoint, the massless contributions cancel in the low block, and ||sign(h_high)−sign(h_high at m=0)||≤μ/(k−R). The squared low-to-high cosine norm is 1/2. With the color sum, the resulting one-body norm is at most C_F μ/k; normal ordering costs at most two excitations in this trial space. Thus the missing matrix norm is bounded by 8 C_F μ/(π²·128²)<0.00034.

Form the finite matrix with the lower grid spinors and current weights from the vacuum enclosure, and with lower sqrt(3) at scale 2^30. In the block products use exact sign(h)=diag(1,−1). The common interaction denominator is 3(2^30)^5(2^40), retaining both cosine factors before the C_F=4/3 multiplication. Round the interaction entry toward zero at scale 10^10, then add each free-energy lower endpoint at that scale. Each F differs by at most η=7/2^30 in norm, hence each of F sign(h) F and P⊗Q differs by at most (2+η)η. The vacuum block's off-diagonal error uses at most √R times the underlying orbital operator error. With Σ w_k<4/3 and the weight and energy grid errors, the finite rounding error is <0.00001 in norm, including final entry rounding. Together with the tail the exact trial matrix differs from the rounded one by less than 0.001 in operator norm.

Use the vacuum-first, lexicographic (s,t) ordering. At R=12 and threshold 6.949, integer fraction-free symmetric elimination reproduces 41 negative directions through the 145 successive nonzero leading minors; the first-pair diagonal is 6.1310908071. At R=13 and threshold 6.967, the same computation gives **42** negative directions through the 170 successive nonzero leading minors. The sign string for R=13 is:
```
-+--+-++------+-+-+++------+-+-+++---+++--+---+------++-++---+++++++-+++-------++-++++++++++++-++---------++++++++++++---------------------------------------+++++++++++++
```
The number of sign changes starts from the positive empty minor. At each step update the remaining upper triangle by (p_k a_ij−a_ki a_kj)/p_(k−1), fixing p_(−1)=1; the divisions are exact. Weyl's inequality places all 42 trial eigenvalues strictly below 6.968. Since e_0≥−0.432, the interacting cutoff e_0+7.4 is at least 6.968. Min–max for the full compact-resolvent operator and vacuum simplicity certify at least **41 positive neutral excitations** below the cutoff, counting multiplicity. There is still no matched upper count or source overlap statement.

### Exact-integer trial matrix check

The following standalone JavaScript reproduces the inertia checks. It does not diagonalize the interacting Hamiltonian or compute an upper count.

```js
const { mat, inertia } = (() => {
const S=10n**18n,pl=3141592653589793238n,ph=pl+1n,P=2n**30n,W=2n**40n,D=10n**10n;
function isqrt(x){if(x<2n)return x;let r=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let u=(r+x/r)>>1n;if(u>=r)return r;r=u;}}
function mat(R,M){const N=R*R+1, B=Array.from({length:N},()=>Array(N).fill(0n)),c=[],b=[],en=[];
const den=3n*P**5n*W,sq3=isqrt(3n*P*P);
const ci=(i,j)=>1+i*R+j;
for(let i=0;i<R+M;i++){const j=BigInt(2*i+1),vlo=pl*j,vhi=ph*j,m=32n*S;const rl=isqrt(vlo*vlo+m*m),rh=isqrt(vhi*vhi+m*m)+1n;
c.push(isqrt(P*P*(rh+vlo)/(2n*rh))); b.push(isqrt(P*P*(rl-vhi)/(2n*rl)));en.push(rl/16n);}
for(let k=1;k<=M;k++){
 const wt=8n*W*S*S/(ph*ph*BigInt(k*k));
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
for (const [r, z] of [[12, 69490000000n], [13, 69670000000n]]) {
  const b = mat(r, 128);
  for (let i = 0; i < b.length; i++)
    for (let j = 0; j < b.length; j++)
      if (b[i][j] !== b[j][i]) throw Error('nonsymmetric matrix');
  console.log(r, inertia(b, z));
}
```
