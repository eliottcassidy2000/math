# Joint dyadic square gates for the first thirteen marked landings

On the [original depth-64 no-111 missed cylinder](https://github.com/eliottcassidy2000/math/blob/f0eb84b08debda4f07d6671a3e386915c7b4c642/research/collatz-missed-phase-first-thirteen-joint-budget-under-277-per-ten-thousand.md), ask for a fresh smaller source at a landing **where the seed plus the landing is square**; the source need not be square. Keep x≥27584393904123. Applying the square gate before the reverse-height budget gives a uniform relative 3-adic covering bound of **0.177%** for all thirteen landings on every original dyadic class. Averaging over the free dyadic coordinate in either coarse branch gives a product-Haar covering bound below **0.049%**. This latter statement does not claim an average on the distribution of depth-64 survivors, or a natural density of integer seeds with actual square chords.

## Exact joint gate

Write x=1019+512·3^14(r+16v); the [two allowed residues](https://github.com/eliottcassidy2000/math/blob/f0eb84b08debda4f07d6671a3e386915c7b4c642/research/collatz-missed-phase-first-thirteen-joint-budget-under-277-per-ten-thousand.md) are r=12,14. At each time j the chord x+y_j is B_j+A_j v. For an affine form with v ranging uniformly over one dyadic cylinder, its output is uniform in the coset b mod 2^t fixed by that cylinder. If nonzero modulo 2^t, its valuation e is fixed; it can be a square only for even e and an odd unit that is compatible with 1 mod 8. The missing unit bits then cost 2^(-max(0,e+3−t)). If the coset is zero, sum the geometric series over even e≥t, giving probability 1/6 for even t or 1/12 for odd t. A single zero has measure zero. This is the same type of marked precision used in [the Pell-index isometry](https://github.com/eliottcassidy2000/math/blob/137f048a5b20fdeb4c637c9e5c8bd4923fdea8ae/research/collatz-twenty-odd-pell-exponent-exact-post-bridge-densities.md), but here the affine chord is tested directly rather than restricted to a Pell ray.

As before 3, 6, and 9 have no fresh edge; the extra absent edge is 11 for r=12 and 12 for r=14. Both branches rule out 1, 4, and now 7 by the dyadic square test. For r=12, step 8 is also impossible, whereas it is always a local square for r=14. The following are exact state weights; each entry lists the extra square-eligible times beyond the always-on times.

- r=12, always 2 and 5: {10}, {10,12}, {10,12,13}, {10,13} with weights (39,1,3,5)/48.
- r=14, always 2, 5 and 8: {}, {10,11}, {11}, {11,13}, {13} with weights (9,6,5,1,3)/24.

In particular, on the second branch 10 and 13 are mutually exclusive, and 10 implies 11. To certify the states, split the common v cylinder by one digit whenever two forms remain uncertain. After at most three splits on any path in the first branch, and two in the second, at most one form remains uncertain. Use its exact geometric weight, not a product of marginal square probabilities.

## Reverse bounds and scope

Apply the cited carry-aware 127/64 superharmonic budget, with outward rounding, to the named landing in each case. No explored path to depth 42 has a stopping cylinder for any of the gated landings, so the following sums are just sums of the terminal frontier weights. Summing all eligible landings is valid for any finer dyadic class; weighting by the joint states is valid in the product of the dyadic and ternary Haar models. The same v is used in all affine forms and all reversed coordinates. Local gates at 2 can choose the included trees; no independence between trees is used.

| Coarse branch | Uniform relative ternary bound | Product-Haar bound |
| --- | ---: | ---: |
| r=12 | 94478671533896752487765590 / 2^96 (<0.120%) | 1834791140029041209892960320 / (48·2^96) (<0.049%) |
| r=14 | 139714755512216829998416233 / 2^96 (<0.177%) | 727639599958657428821596278 / (24·2^96) (<0.039%) |

The reverse budget covers every finite reverse length, not later forward landings. This is stronger than simply carrying the [first-nine dyadic veto](https://github.com/eliottcassidy2000/math/blob/60b9d5a422743f59039b2f4b21bdcb0bd170c969/research/collatz-missed-phase-square-chord-first-nine-joint-under-four-per-thousand.md) forward, but remains a covering bound, not an integer realization or a Collatz proof.

```js
const min=27584393904123n,U=1n<<96n; let m0,X0,S0;
const cd=(a,b)=>(a+b-1n)/b;
function sr(n){if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
function root(a,b){let f=U*a/b;for(let i=0;i<6;i++)f=sr(U*f);if(!f)throw Error('insufficient precision');return f;}
if(cd(U*U*1000n**2n,1999n**2n*root(1000n,1999n))+cd(U*U*9n,12n*root(3n,2n))>=U)throw Error('superharmonic multiplier');
let T,early;let count=0,sum=0n,last;
function go(y,a,r,m,k,D,j){
 const X=X0+S0*r,S=S0*m,h=X>=min?0n:cd(min-X,S);
 const xn=X+S*h+1n,yn=y+a*h+1n;
 let [b,c]=xn*a>=S*yn?[xn,yn]:[S,a];
 if(j&&b>c){early.set(r+":"+m,[r,m]);return;}
 if(j===D){count++;sum+=cd(U*U*b*b*m0*3n**BigInt(k),c*c*m*root(b,c));return;}
 if(j||last)go(2n*y,2n*a,r,m,k,D,j+1);
 if(!j&&last)return;
 if(k){
   if(y%3n===2n)go((2n*y-1n)/3n,2n*a/3n,r,m,k-1,D,j+1);
 }else{
   let i=0n;while((y+a*i)%3n!==2n)i++;
   go((2n*(y+a*i)-1n)/3n,2n*a,r+m*i,3n*m,0,D,j+1);
 }
}
function run(D,pin,N){T=[];early=new Map();m0=pin===null?3n**14n:1n;X0=pin===null?507n:1019n+512n*3n**14n*BigInt(pin);S0=pin===null?512n:512n*3n**14n*16n;
const r0=pin===null?1n:0n;
for(let j0 of N){
 let y=X0+S0*r0,a=S0*m0,k=14;for(let j=0;j<j0;j++){last=y%2n===1n;if(last){y=(3n*y+1n)/2n;a=3n*a/2n;k++;}else {y/=2n;a/=2n;}}
 count=0;sum=0n;go(y,a,r0,m0,k,D,0);T.push([j0,count,sum,early.size]);
 }
 let distinct=[];for(let e of [...early.values()].sort((a,b)=>a[1]<b[1]?-1:a[1]>b[1]?1:0)){if(!distinct.some(([r,m])=>e[0]%m===r))distinct.push(e);}
 const hit=distinct.reduce((a,[r,m])=>a+cd(U*m0,m),0n);
 return {T,hit,distinct,total:hit+T.reduce((s,x)=>s+x[2],0n)};
}

const S=8192n*3n**14n;
function v2(z){let i=0;while(z%2n===0n){z/=2n;i++;}return i;}
function mod(a,m){return ((a%m)+m)%m;}
function forms(r,J){
 let X=1019n+512n*3n**14n*BigInt(r),y=X,a=S,last=0n,out=[];
 for(let j=1;j<=13;j++){
 last=y%2n;if(last){y=(3n*y+1n)/2n;a=3n*a/2n;}else{y/=2n;a/=2n;}
 if(J.includes(j))out.push([j,X+y,S+a]);
 }return out;
}
function gate(b,a){let t=v2(a),b0=mod(b,1n<<BigInt(t));
 if(!b0)return t%2?1:2;
 let e=v2(b0),k=Math.min(3,t-e);
 return e%2||mod(b0>>BigInt(e),1n<<BigInt(k))!==1n?0:[0,3,6,12][k];
}
function dist(r,J){
const F=forms(r,J);let out=new Map(),depth=0;const factor=3n<<40n;
function add(J,n){let k=J.join();out.set(k,(out.get(k)??0n)+n);}
function go(u,H,n){
 const yes=[],maybe=[];
 for(let [j,b,a] of F){const p=gate(b+a*u,a*H);if(p===12)yes.push(j);else if(p>0)maybe.push([j,p]);}
 if(maybe.length<=1){depth=Math.max(depth,n);const z=factor/H;
    if(!maybe.length){add(yes,z);return;}
    let [j,p]=maybe[0],m=BigInt(p),w=z*m/12n; if(z*m%12n)throw Error();
    add(yes,z-w);add([...yes,j].sort((a,b)=>a-b),w);return;
 }
 if(n>30)throw Error("depth");
 go(u,2n*H,n+1);go(u+H,2n*H,n+1);
}go(0n,1n,0);return {depth,rows:[...out].sort((x,y)=>x[0].localeCompare(y[0])).map(([k,p])=>[k,String(p/(1n<<BigInt(40-depth-2))),Number(p)/Number(factor)]),denom:3*2**(depth+2)};
}

const records=[
 [12,[2,5,10],[10,12,13],48n,[["10",39],["10,12",1],["10,12,13",3],["10,13",5]],
  94478671533896752487765590n,1834791140029041209892960320n],
 [14,[2,5,8],[10,11,13],24n,[["",9],["10,11",6],["11",5],["11,13",1],["13",3]],
  139714755512216829998416233n,727639599958657428821596278n]];
for(let [r,base,J,D,expected,top,mixed] of records){
 const d=dist(r,J);
 const rows=d.rows.map(([k,n])=>[k,Number(BigInt(n)*D/BigInt(d.denom))]);
 if(JSON.stringify(rows)!==JSON.stringify(expected))throw Error("joint square gate");
 let M=new Map();
 for(let [j,b,a] of forms(r,[1,2,3,4,5,6,7,8,9,10,11,12,13])){
   const p=gate(b,a);
   if(![...base,...J].includes(j)&&p&&![3,6,9,r===12?11:12].includes(j))
    throw Error("missing square gate");
   if(base.includes(j)&&p!==12)throw Error("always-square");
 }
 const X0=1019n+512n*3n**14n*BigInt(r);let y=X0;
 for(let j=1;j<=13;j++){
   const odd=y%2n===1n;y=odd?(3n*y+1n)/2n:y/2n;
   if([3,6,9,r===12?11:12].includes(j)&&(odd||y%3n!==1n))throw Error("missing incoming-edge veto");
 }
 for(let j of new Set([...base,...J])){let q=run(42,r,[j]);if(q.distinct.length)throw Error("unexpected stops");M.set(j,q.total);}
 const add=J=>J.reduce((a,j)=>a+M.get(j),0n);
 let F=rows.reduce((a,[k,n])=>a+BigInt(n)*add([...base,...(k?k.split(",").map(Number):[])]),0n);
 if(add([...new Set([...base,...J])])!==top||F!==mixed)throw Error("mass");
 console.log(r,rows,String(top),String(F),String(D));
}
```
