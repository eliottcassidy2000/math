# One-hole rigidity at 51 eighth-power transversal primes

At every eighth-power transversal prime 71<p<250000 (51 primes), **any m=(p−1)/8 full tiles either perfectly partition the nonzero wheel, or miss at least two addresses**, even allowing repeated steps. Moreover every perfect tiling in that range is one full eighth-power coset of steps. This extends the [one-hole obstruction at 3617](https://github.com/eliottcassidy2000/math/blob/5420d14d4168bdfce7371c26334f8766dbb0a988/research/gilbreath-one-extra-hole-prefix-forces-full-tiling-rigidity.md), and is independent of the prefix. In particular the one-extra ratio C/K=−1/2 has a unique minimum bank at **all 51** primes: drop its marked tile from its canonical coset. This is about normalized residues, not physical lifts or consecutive primes.

## Quotient-log screen

A single hole h forces a single duplicate y. In eighth-power log colors they must be in the same lane, since every tile hits every lane once. Multiplying the entire wheel by a unit puts h at any fixed named address; the replay uses −71/2, so the same argument applies to the one-extra prefix without changing it. Write log(y)−log(h)=8δ, where 0<δ<m.

Use the [quotient-log carry ledger](https://github.com/eliottcassidy2000/math/blob/cf8b02a146f073d978e74254d75750edfa3ebfe5/research/gilbreath-quotient-log-moments-close-two-equal-ratio-wheel-exceptions.md) with eight count unknowns and a common quotient sum T. Subtract a perfect reference tiling. The lane equations have exactly one changed right-hand side, δ in the defective lane, and the count-sum equation is unchanged. On each prime power q|m where the matrix has a unit-pivot inverse, solve once with right-hand side 1 in the defective lane. Reduce δ times this answer modulo q. A singular factor is simply omitted in this screen. CRT glues the certified count residues modulo K|m; if their eight least representatives already sum to more than m, no nonnegative count vector can correspond to δ. Thus ignoring singular factors can only keep extra candidates.

For every prime-field character vanishing on the stencil, the remaining defect needs y^e=h^e, i.e. 8eδ≡0 mod p−1. After the quotient and prime-field tests, 22 primes retain candidates. Three auxiliary characters suffice for the costly cases: use image 5 in F₅₃ at p=137177, and images 473 in F₆₄₁ and 555 in F₃₃₅₉ at p=214913. The code checks that these are characters and that their sums on the stencil vanish. This leaves 1,381 deltas, across 21 primes.

## Binary weight and perfect-tiling rigidity

Pass from incidences to parity. Even if some tiles repeat, their parity step mask must weigh at most m. In every remaining prime the gcd of the log-stencil polynomial A(X) and X^(p−1)−1 over F₂ is 1+X+⋯+X^7. The kernel is precisely the even toggles of entire colors. Invert the single defect pair 1+X^8 modulo that gcd once. The response to 1+X^(8δ) is the XOR of the δ rotations of that inverse by 8j, 0≤j<δ. Obtain it by binary doubling, rotate it by log(h), then add a reference coset. Minimizing weight over even color toggles gives the exact minimum for the defect transcript. For all 1,381 cases this minimum exceeds m. For example the lower bound at 15377 is 7,524 vs 1,922; at 137177 it is 67,753 vs 17,147.

Finally for each divisor d of p−1 not dividing 8, the replay finds a primitive d-th root in F_p at which the log stencil is nonzero. If the stencil vanished at a complex primitive d-th root then its integral polynomial would be divisible by Φ_d, and would vanish at all the primitive d-th roots in F_p. Hence no such complex vanishing occurs. Fourier-transforming the exact tiling identity shows that the step indicator is supported in frequency on the characters of order dividing 8; in physical log coordinates it is constant in each eighth-power coset. The total size m forces precisely one full coset. Restoring the marked tile at ratio −1/2 chooses this coset; since the prefix leaves only one possible hole, the previous obstruction applies before the exact-tiling classification.

## Replay

```js
function pow(x,n,p){let a=1;while(n){if(n%2)a=a*x%p;x=x*x%p;n=Math.floor(n/2);}return a;}
function gcd(a,b){return b?gcd(b,a%b):a;}
function inv(a,m){let b=m,v=1,w=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[v,w]=[w,v-q*w];}return a===1?(v%m+m)%m:0;}
function primes(H){let S=new Uint8Array(H);for(let i=2;i*i<H;i++)if(!S[i])for(let j=i*i;j<H;j+=i)S[j]=1;return Array.from(S.keys()).filter(p=>p>71&&!S[p]&&p%8===1&&new Set(Array.from({length:8},(_,i)=>pow(i+1,(p-1)/8,p))).size===8);}
function test(p){
 const N=p-1,m=N/8,rho=(p-71)*((p+1)/2)%p,lg=new Int32Array(p);let g;
 for(g=2;g<p;g++){lg.fill(-1);let x=1,i=0;for(;i<N&&lg[x]<0;i++,x=x*g%p)lg[x]=i;if(i===N)break;}
 const e=Array(8).fill(null);for(let j=1;j<=8;j++)e[lg[j]%8]=lg[j];
 const a=lg[rho], lane=a%8, M=Array.from({length:8},(_,r)=>[...Array.from({length:8},(_,c)=>(c+e[(r-c+8)%8]-r)/8),1]);M.push([1,1,1,1,1,1,1,1,0]);
 let all=Array(9).fill(0),K=1,left=m,profile=[];
 for(let d=2;left>1;d++){
  if(left%d)continue;let q=1;while(left%d===0){left/=d;q*=d;}
  const mod=x=>(x%q+q)%q, A=M.map((v,j)=>v.concat(+(j===lane)).map(mod));
  const piv=[];for(let j=0;j<9;j++){const r=A.findIndex((v,i)=>i>=piv.length&&inv(v[j],q));if(r<0)continue;
   const t=piv.length;piv.push(j);[A[r],A[t]]=[A[t],A[r]];const I=inv(A[t][j],q);A[t]=A[t].map(x=>mod(x*I));
   for(let i=0;i<9;i++)if(i!==t){const f=A[i][j];A[i]=A[i].map((v,k)=>mod(v-f*A[t][k]));}
  }
  profile.push([q,piv.length]);if(piv.length===9){
   const f=inv(K%q,q);all=all.map((v,i)=>v+K*mod((A[i][9]-v)*f));K*=q;
  } 
 }
 const moments=[];
 for(let d=1;d<m;d++){
  const s=all.slice(0,8).reduce((s,v)=>s+v*d%K,0);if(s<=m)moments.push(d);
 }
 let after=moments;
 const zeros=[];
 if(after.length)for(let k=1;k<N;k++){
  const order=N/gcd(k,N);if(order<=8&&8%order===0)continue;
  if(e.reduce((s,v)=>s+pow(g,k*v%N,p),0)%p===0){
   zeros.push(k);after=after.filter(d=>8*k*d%N===0);if(!after.length)break;
  }
 }
 const possible=[];for(let d=2;d<=N;d++)if(N%d===0&&(d>8||8%d)){
 if(e.reduce((s,v)=>s+pow(g,N/d*v%N,p),0)%p===0){
  let ok=true;for(let k=2;k<d;k++)if(gcd(k,d)===1&&e.reduce((s,v)=>s+pow(g,N/d*k*v%N,p),0)%p!==0){ok=false;break;}
  if(ok)possible.push(d);
 }}
 return {p,g,m,lane,profile,count:moments.length,after,zeros,possible};
}
function applyAux(R){
 const F={137177:[[53,5]],214913:[[641,473],[3359,555]]};
 for(const r of R)for(const [ell,z] of (F[r.p]??[])){
  for(let d=2;d*d<=ell;d++)if(ell%d===0)throw Error("not a field");
  const p=r.p,m=r.m;if(z===1||pow(z,p-1,ell)!==1)throw Error("character");
  const E=[];for(let j=0,x=1;j<p-1;j++,x=x*r.g%p)if(x<=8)E.push(j);
  if(E.length!==8||E.reduce((s,j)=>s+pow(z,j,ell),0)%ell!==0)throw Error("stencil");
  r.after=r.after.filter(d=>pow(z,8*d,ell)===1);
 }
 return R;
}
function parity(row){
 const {p,g,m,lane,after}=row,N=p-1,L=new Int32Array(p);if(!after.length)return [];
 for(let j=0,x=1;j<N;j++,x=x*g%p)L[x]=j;
 const a=L[(p-71)*((p+1)/2)%p], b=L[(p-9)*((p+1)/2)%p];
 const E=Array.from({length:8},(_,i)=>L[i+1]);
 const bit=i=>1n<<BigInt(i);
 function deg(x){if(!x)return -1;const t=x.toString(16);return 4*t.length-4+(31-Math.clz32(parseInt(t[0],16)));}
 function div(x,y){let q=0n,j=deg(y);while(deg(x)>=j){const t=deg(x)-j;q^=bit(t);x^=y<<BigInt(t);}return [q,x];}
 function mul(x,y){let z=0n;if(deg(x)<deg(y))[x,y]=[y,x];while(y){const b=y&-y;y^=b;z^=x<<BigInt(deg(b));}return z;}
 const V=E.reduce((s,j)=>s^bit(j),0n),F=bit(N)^1n;
 let x=F,y=V,u=0n,v=1n;
 while(y){const[q,r]=div(x,y);[x,y]=[y,r];[u,v]=[v,u^mul(q,v)];}
 const G=x;
 if(G!==255n)return {unsolved:true,gcd:deg(G)};
 const K=div(F,G)[0];
 const base=Array.from({length:8},(_,c)=>{let q=0n;for(let j=c;j<N;j+=8)q^=bit(j);return q});
 const one=div(mul(u,div(1n^bit(8),G)[0]),K)[1], all=bit(N)-1n;
 const rot=(v,k)=>{k%=N;const b=BigInt(k);return ((v<<b)|(v>>BigInt(N-k)))&all;};
 function shiftsteps(d){if(!d)return 0n;const q=shiftsteps(d>>1);const v=q^rot(q,8*(d>>1));return d&1?v^rot(one,8*(d-1)):v;}
 const pop=x=>(x.toString(2).match(/1/g)||[]).length;
 return after.map(d=>{const W=base[b%8]^rot(shiftsteps(d),a),c=base.map(t=>pop(t&W)),z=c.reduce((s,n)=>s+Math.min(n,m-n),0),odd=c.filter(n=>2*n>m).length%2;
 return [d,z+(odd?Math.min(...c.map(n=>Math.abs(m-2*n))):0)];});
}
const rows=primes(250000).map(test);
if(rows.length!==51||rows.some(x=>x.possible.length)||rows.filter(x=>x.after.length).length!==22)throw Error("screen");
applyAux(rows);
if(rows.filter(x=>x.after.length).length!==21||rows.reduce((s,x)=>s+x.after.length,0)!==1381)throw Error("auxiliary census");
for(const r of rows)if(r.after.length){
 const W=parity(r);
 if(!Array.isArray(W)||W.length!==r.after.length||W.some(([d,w])=>w<=r.m))throw Error("binary weight");
}
```
