# A moving hole gives five folds at arbitrarily late depth, beating the popcount rule

The [binary-digit peeling construction](https://github.com/eliottcassidy2000/math/commit/e7ed4dbe9a0544737092ed017b7c57436828e014) uses 1+popcount(d+1) balanced midpoint folds and is often optimal in the abstract normalized binary process. It is **not** always optimal. For every power of two m>=4 there is a positive integer, parity-preserving guarded one-point move that first erases at d=2m−2 with exactly **five balanced folds**. At d=30,62,126 this beats the digit budget 6,7,8. The abstract binary process needs all five at those three depths by the independent sparse check below. No lower bound is claimed for arbitrary signed histories.

## The hole schedule

Use the usual normalized perturbation of a single point: initially two adjacent opposite half-gap variations. Two common signed updates make consecutive unit variations (1,1,1,1); subsequent common updates can implement binary Pascal. At depth m−2 the variation is the full row of m ones. Remove **one interior** tap, position a with 1<=a<=m−2. One passive step would have produced the two outer endpoints of P_m, but the missing tap creates a new adjacent pair at positions a,a+1. Fold the two outer endpoints and keep that pair. After m−1 more passive steps the pair has just two endpoints, since P_(m−1)·(1+X)=P_m. Fold them both. The fold counts by layer are 1,2,2 at m−2,m−1,2m−2. This is not a permutation or reflection of the set-bit peeling schedule.

## An integer lift despite overlapping fold cones

The last cone reads both previous outer fold sites, so disjoint-cone integration is not sufficient. Instead use the [bit-reversal signed shortcut](https://github.com/eliottcassidy2000/math/commit/ea541fa27d65502061cf13541a1c15eaab9a164a) on a periodic template.

Take the cyclic bit-reversal word u of length m/2 with entries powers of 2 and reverse/rotate it so u_0=1 and u_1=K=max u. Define a periodic word z of period m by interleaving 2u_j and (2K+1)u_j. Its cyclic difference rows D^t z are strictly positive for 1<=t<m, by the same interleaving induction as the finite template, and D^m z is zero. In D z exactly one site per period has value 1, the transition from 2K+1 to 2K; all others have values at least 2. For t>=2 and t<m all heights are at least 2: even rows interleave the two scaled copies of a strictly positive row of u; for odd rows the smaller row has max at most K−1 as soon as one difference has been taken.

In the strict comparison chamber below time m, the influence coefficient of a single z site in any row has magnitude at most one. Prove this by induction on the interleaving recursion: an even row reads only one parity via the smaller template, and an odd row differences two adjacent such entries of opposite parity, so at most one depends on the marked site. The endpoint expression at time m follows by splitting the parity rails once more, as in the linked finite result; it applies locally even where the final endpoints are equal on the periodic baseline. Thus perturbing one z mark by ±1 away from the two endpoints of the exceptional first-row comparison preserves the earlier chamber and has terminal effect only at the two endpoints at distance m. Indeed every affected earlier comparison then has baseline magnitude at least 2, so the signed linear change cannot cross zero. Its two first-row variations have the same sign because z zigzags; choose the direction making them both +1.

Let the m ones at time m−2 occupy [b,b+m−1], and put the hole at h=b+a. Use the periodic w=D z as the midpoint row at time m−1, shifted so that w_(b−1)=w_(b+m−1)=1, and use the preceding perturbation of z_h to give its unit adjacent variations at h−1,h. To lift one row back, set midpoint u_h=1 and integrate away from the hole, using comparison magnitudes w_i and signs outward from this minimum. At the two outer fold locations b−1,b+m−1 instead use midpoint comparison zero; their outgoing midpoint is 1 from the unit perturbation. At h−1,h the outward signs send the opposite raw changes to the required two positive ones. Every active non-hole site in u has height >1. To go back through the hole fold, set its midpoint comparison zero, and take all other signs from the initial Pascal pulse. Earlier rows now lift by signed integration with large common constants, guaranteeing positivity and preserving the prescribed common signs. All parameters can be integral; the two raw words differ by (+2,−2) on their central half-gaps. Only the five indicated gates have opposite signs and equal outputs; simultaneous final zeros elsewhere are harmless. The two branches remain distinct through time d−1. Thus all independent copies can keep fixed joins with sufficiently many guards.

## Exact abstract checks

After the forced first two layers put the mask at 15. For each later depth, passive update u=v XOR (v<<1) is injective. Taking out any subset to leave w costs wt(u)−wt(w), so a minimum-over-supersets transform updates the optimum in O(d 2^d), not O(3^d). Keep an intermediate zero invalid when asking for first erasure at a later time. This confirms the digit count through d=24; the anomalous optimal schedules already exist at d=14 (108 optima, of which 96 are ordinary set-bit peeling in some order and direction).

For d=30,62,126 it suffices to disprove a budget of four. Terminal parity weight must be even. Without earlier folds the final weight is m·2. Otherwise at most two earlier taps are permitted, and the final weight must be two. The two-tap replay below tests the exact Pascal correction and whether both prior taps are active. There are no legal solutions. The integer witnesses were independently replayed at m=4,8,16,32,64 for every interior hole, checking positivity, both sign tapes, and first erasure.

```js

const abs=v=>v<0n?-v:v;
function make(m,a){
const d=2*m-2,n=2*d+2,s=m-2,b=m,h=b+a,M=m/2,r=Math.log2(M);
const rev=j=>{let z=0;for(let it=0;it<r;it++){z=2*z+(j&1);j>>=1;}return z;};
const u=Array.from({length:M},(_,j)=>1n<<BigInt(rev((M-j)%M)));const A=2n*u[1]+1n;
const Z=Array.from({length:m},(_,i)=>(i&1?A:2n)*u[i>>1]);
const z=i=>Z[((i-b+2)%m+m)%m];const w=i=>abs(z(i+1)-z(i));
if(w(b-1)!==1n||w(b+m-1)!==1n)throw Error("phase");
let cur=Array(n-s).fill(1n);for(let i=h-1;i>=0;i--)cur[i]=cur[i+1]+(i===b-1?0n:w(i));
for(let i=h;i+1<cur.length;i++)cur[i+1]=cur[i]+(i===b+m-1?0n:w(i));
let v=Array(n).fill(0n);v[d]=1n;v[d+1]=-1n;const v0=[...v],tapes=[];
for(let j=1;j<=s;j++){const q=v.slice(1).map((x,i)=>x-v[i]);const e=q.map((x,i)=>j===s&&i===h?0n:(x<0n?-1n:1n));tapes.push(e);v=q.map((x,i)=>x*e[i]);}
if(v.some((x,i)=>x!==+(i>=b&&i<b+m&&i!==h)&&x!==BigInt(+(i>=b&&i<b+m&&i!==h))))throw Error("pulse");
for(const e of tapes.reverse()){const p=[0n];for(let i=0;i<e.length;i++)p.push(p.at(-1)+e[i]*cur[i]);const min=p.reduce((a,b)=>a<b?a:b);cur=p.map(x=>x-min+4n);}
let X=cur.map((x,i)=>x+v0[i]),Y=cur.map((x,i)=>x-v0[i]);const folds=[];
for(let j=1;j<=d;j++){
const Q=X.slice(1).map((x,i)=>x-X[i]),R=Y.slice(1).map((x,i)=>x-Y[i]);
if(Q.some((x,i)=>(!x||!R[i])&&!(j===d&&!x&&!R[i])))throw Error("tie "+m+","+a+","+j);
for(let i=0;i<Q.length;i++)if((Q[i]>0n)!==(R[i]>0n)){if(abs(Q[i])!==abs(R[i]))throw Error("unbalanced "+m+","+a+","+j);folds.push([j,i]);}
X=Q.map(abs);Y=R.map(abs);if(X.every((x,i)=>x===Y[i])!==(j===d))throw Error("latency "+m+","+a+","+j);
}
if(folds.length!==5)throw Error("count");
return {m,a,d,folds,first:cur.slice(0,4).map(String),maxDigits:Math.max(...cur.map(x=>x.toString().length))};
}
for(const m of [4,8,16,32,64])for(let a=1;a<m-1;a++)make(m,a);

function check(D){
const P=[1n];for(let t=1;t<=D+1;t++)P.push(P[t-1]^(P[t-1]<<1n));
const taps=[];for(let t=3;t<D;t++)for(let a=0;a<=t+1;a++)taps.push([t,a,1n<<BigInt(a),P[D-t]<<BigInt(a)]);
const two=x=>{if(!x)return false;let y=x&(x-1n);return !!y&&!(y&(y-1n));};
const pop=x=>{let k=0;while(x){x&=x-1n;k++;}return k;};
let first=null,good=0,tot=0,checked=0,noEarly=pop(P[D+1]);
for(let i=0;i<taps.length;i++){const [t,a,b,x]=taps[i];if(!(b&P[t+1]))continue;
if(two(P[D+1]^x)){good++;first??=[[t,a]];}
for(let j=i+1;j<taps.length;j++){
 const [u,c,e,y]=taps[j];tot++;
 if(!two(P[D+1]^x^y))continue;
 checked++;if(e&(P[u+1]^(P[u-t]<<BigInt(a)))){good++;first??=[[t,a],[u,c]];}
}}
return{D,noEarly,taps:taps.length,tot,checked,good,first};}

for(const d of [30,62,126])if(check(d).good)throw Error("unexpected four-fold path");
```
