# Exact span of the dyadic opening with prescribed payload rows

The [independent two-tape lift](https://github.com/eliottcassidy2000/math/blob/bba23ec0e5b0d04b8a8681889213b2b550c9712b/research/gilbreath-two-tape-simultaneous-dyadic-chamber-lift.md) installs two second-difference rows at depth four. Here we price those **specific** rows, including named signs if they are supplied. The optimization ranges over all strict increasing integer tapes whose depth-four stencil is ±(1,0,−2,0,1) at every translate. This is the exact opening gate, by [the sign inversion and sorted-gap argument](https://github.com/eliottcassidy2000/math/blob/2565d5b1c636f7c8f1e07dbabb75aa1497d0e48b/research/gilbreath-depth-four-dyadic-opening-sharp-span-and-prime-wheel.md). Later two-phase simulation follows if the specified output already has the required height separation on its downstream parity rows. Without that hypothesis this only claims the opening.

## The signed payload is one translated walk

For L gaps let K_i=y_(i+4)−2y_(i+2)+y_i, i=0,…,L−4, all nonzero. This is the interleaving of the two prescribed **signed** second differences (including any specified scale). Let B=|Δg| with g=Δy. Choose B increasing by considering both orientations of the gap list; reflection reverses K without negating it. Let p be the parity of the lower gap track and set ε_i=+1 on that parity, −1 elsewhere. Put C_i=B_(i+1)−B_i. The operator identity gives ΔC_i=ε_i K_i. Thus C is determined up to its first value. If P is the walk from 0 with increments ε_i K_i, choose C=P−min P+1. This is the smallest positive translate and is feasible, because K has no zero entry.

Set a=⌈(L−p)/2⌉ (the length of the lower track), u=L−a, and define the rank weight w_(2j+p)=u+1+j on the lower-track differences, w_(2j+1−p)=u−1−j on the upper-track differences, truncating to 0≤i<L−2. Set the least sorted gap and the separator B_0 to 1. The exact minimum for the chosen orientation and p is

    L(L+1)/2 + Σ_i w_i(C_i−1).

The gap minimum, separator, and walk translation may be chosen independently, and increasing any of them strictly increases the span. Thus choose the least of four evaluations, in O(L) arithmetic. For each evaluation the same tape minimizes the largest gap in that phase (replace the weighted sum by its unweighted version and the base by L).

## If only the two absolute rows are supplied

Write R=|K|. Now ΔC_i=±R_i freely. For any walk the minimizing translate has min C=1 and max C≤S+1 with S=ΣR_i, so a finite dynamic program is exact. Initialize F_0(c)=w_0(c−1) for c∈[1,S+1]. For each i update

    F_(i+1)(d) = w_(i+1)(d−1) + min(F_i(d−R_i),F_i(d+R_i))

with out-of-range costs infinite. Take the best final cost over all d, orientations and phases, adding the triangular baseline. Time O(LS) and space O(S) for the value. This is an optimization of integer lifts of the given row values, not a count of prime windows. It can save span: K=(2,1,3) needs 34 with signs retained, versus 32 if only magnitudes are requested.

## A signed prime wheel is just three finite knobs

For odd-prime tapes interpret g as half-gaps. Within a fixed orientation and phase the entire signed fiber consists of: lift the smallest sorted gap by b≥0, lift the separator by s≥0, lift C by t≥0. Their extra span costs are respectively Lb, us, and tΣw_i. Each gap and each cumulative offset is integral-affine in b,s,t. To impose a fixed wheel of modulus W, enumerate b,s,t in 0,…,W−1 and retain a triple iff the resulting full offsets admit a common starting residue whose translates are all units mod W. Reducing any lift parameters mod W preserves every offset residue and decreases cost, so this really is the exact minimum within the wheel. The shared starting residue can be tested prime by prime by missing-class lookup and CRT. For K=(2,1,3) the half-span rises from 34 to 46 on the wheel 15. One attaining ordered half-gap list is (6,7,5,10,3,15), with starting phase 2 mod 15; reflect this list if needed to restore the prescribed orientation. This tests endpoints only and does not guarantee prime values or consecutiveness.

## Replay

The integer checker compares the dynamic program to all signs on 10,920 phase/magnitude instances (payload length 1 through 6, entries 1 through 4). It checks every signed primitive, forward stride-two read and gap sum used in that comparison, and recomputes the wheel example.

```js

const abs=x=>Math.abs(x);
function D(a){return a.slice(1).map((u,i)=>abs(u-a[i]));}
function liftRep(g){
 let x=[0];for(const v of g)x.push(x.at(-1)+v);
 let a=x,w=x.map((_,i)=>x.map((_,j)=>+(i===j)));
 for(let r=0;r<4;r++){
  const d=a.slice(1).map((z,i)=>z-a[i]),s=d.map(Math.sign);
  if(s.includes(0))return false;
  w=w.slice(1).map((u,i)=>u.map((z,j)=>s[i]*(z-w[i][j])));
  a=d.map(abs);
 }
 return w.every((u,i)=>u.every((v,j)=>v===u[i]*([1,0,-2,0,1][j-i]??0)));
}
function construct(L,phase,seam,C){
 const low=Math.floor((L+1-phase)/2), out=Array(L);
 let pos=1;
 for(let j=low-1;j>=0;j--){
   out[2*j+phase]=pos;
   if(j)pos+=C[2*(j-1)+phase];
 }
 pos+=seam;
 for(let j=0;2*j+1-phase<L;j++){
   out[2*j+1-phase]=pos;
   if(2*j+3-phase<L)pos+=C[2*j+1-phase];
 }
 return out;
}

const sum=a=>a.reduce((s,x)=>s+x,0);
function weights(L,p){
 const m=Math.floor((L+1-p)/2),u=L-m;
 return Array.from({length:L-2},(_,i)=>i%2===p?u+1+(i>>1):u-1-(i>>1));
}
function marked(K,p){
 let C=[0];
 for(let i=0;i<K.length;i++)C.push(C.at(-1)+(i%2===p?K[i]:-K[i]));
 const min=Math.min(...C);C=C.map(x=>x-min+1);
 const L=K.length+3,w=weights(L,p);
 return {C,span:L*(L+1)/2+sum(w.map((x,i)=>x*(C[i]-1)))};
}
function blind(R,p){
 const S=sum(R),L=R.length+3,w=weights(L,p),end=S+1;
 let F=Array(end+1).fill(Infinity);for(let s=1;s<=end;s++)F[s]=w[0]*(s-1);
 for(let i=0;i<R.length;i++){
  const G=Array(end+1).fill(Infinity);
  for(let s=1;s<=end;s++)for(const t of [s-R[i],s+R[i]])if(t>=1&&t<=end)
     G[t]=Math.min(G[t],F[s]+w[i+1]*(t-1));
  F=G;
 }
 return L*(L+1)/2+Math.min(...F);
}
let count=0;
for(let k=1;k<=6;k++){
 function go(R){
  if(R.length<k){for(let j=1;j<=4;j++)go([...R,j]);return;}
  for(let p=0;p<2;p++){
   let best=Infinity;
   for(let mask=0;mask<1<<k;mask++){
    const K=R.map((r,i)=>mask>>i&1?-r:r),a=marked(K,p);
    best=Math.min(best,a.span);
    const g=construct(k+3,p,1,a.C);
    const y=[0];for(const v of g)y.push(y.at(-1)+v);
    if(K.some((v,i)=>v!==y[i+4]-2*y[i+2]+y[i]))throw Error('sign');
    if(sum(g)!==a.span)throw Error('span');
   }
   if(blind(R,p)!==best)throw Error('DP');
   count++;
  }
 }
 go([]);
}
if(count!==10920)throw Error('count '+count);

function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function sharedStart(g,W){
 let offsets=[0]; for(const x of g)offsets.push(offsets.at(-1)+2*x);
 for(let t=0;t<W;t++)if(offsets.every(x=>gcd(x+t,W)===1))return t;
 return null;
}
function wheel(K,W){
 let best=null,L=K.length+3;
 for(const A of [K,[...K].reverse()])for(let p=0;p<2;p++){
   const {C,span}=marked(A,p),u=L-Math.floor((L+1-p)/2),v=sum(weights(L,p));
   for(let b=0;b<W;b++)for(let s=0;s<W;s++)for(let t=0;t<W;t++){
    const cost=span+L*b+u*s+v*t;if(best&&cost>=best.cost)continue;
    const g=construct(L,p,1+s,C.map(x=>x+t)).map(x=>x+b);
    const start=sharedStart(g,W);if(start!==null)best={cost,g,start};
   }
 }
 return best;
}
console.log(wheel([2,1,3],15));

```
