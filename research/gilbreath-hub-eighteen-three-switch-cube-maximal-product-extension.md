# The marked depth-18 cube expands to 51 independently variable blocks

Keep [the published anchor and its three switches](https://github.com/eliottcassidy2000/math/blob/f9ffd29d69cf8caa21aa31357bc83263738efaa5/research/gilbreath-hub-eighteen-window-independent-physical-cube.md), including their original physical locations and both marked values. A *product extension* allows a set of digits at each of the 90 choice blocks. A long prime must keep one start phase over the entire extension.

- With just the long bank imposed, the exact maximum is **54 variable blocks**, and the largest volume is **2^37·3^17**. One product achieves both.
- Keep each named short test off on its off layer, and give it a common passing phase on its on layer. Fix the marked blocks to their two marked values for this version. The exact maximum is **51 variable blocks**, and the maximum volume is **2^37·3^14 = 657,366,253,849,018,368**. One product again achieves both. Every combination of the extra free digits preserves the truth table of the three marked switches. The three already forced losses are still forced by the long-bank conditions.

This is an anchored maximum. It does not assert global maximality after moving the three switches, dropping the anchor, or allowing passing phases to vary within a layer.

## Proof of the optimization

Encode a product by its deleted digit set. The anchor and the named switch values are mandatory. Each required long prime or short pass layer supplies a disjunction: for some allowed phase, the deletions must contain all digits excluded by that phase, ignoring the switch's inactive digit in a short layer. Discard phase masks that exclude mandatory digits and discard any mask containing a smaller candidate from the same disjunction.

A short off layer forbids *every* phase. For any phase already rejecting the switch's off digit there is nothing to do. Otherwise, a product meets the phase box exactly when every coordinate still has at least one digit the phase accepts. To keep that phase out, choose one coordinate and delete all the digits it accepts there. Any such choice that deletes a mandatory digit is invalid. This gives a disjunction of deletion masks for each still-relevant off-layer phase. The direction of this quantifier matters: requiring just one rejecting phase would not certify an off layer.

For each disjunction, force the common part of its candidate deletions and erase the constraint once any candidate is contained in the current deletion mask. The remaining long-only instance has only ten nontrivial disjunctions; with the short layers it has nine after forced cuts. Recursively choose one mask from an unresolved disjunction. This enumerates every feasible solution up to supersets of the enumerated deletion sets. Volume and number of variable blocks are both nonincreasing under further deletions, so the branch bounds are exact. In particular this is at once a finite gluing test and a read of joint capacity, not an estimate obtained by multiplying single-switch success rates.

The same phase choices certify every tape in the optimum. The transfer to the arithmetic gluing question is that a family of independently legal edits is not yet a common marked lift; the product certificate proves the stronger common-lift statement in this finite model. No prime run or absolute shtuka is constructed.

## Replay

Generate `blocks` from the [named five-block compiler](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md), then run:

```js

const V=blocks.filter(b=>b.length>1),A=[2,96,37,12,24,72,17,0,23,79,12,72,6,12,0,6,72,0].flatMap(w=>[36,12,6,3,1].map((q,i)=>Math.floor(w/q)%V[i].length));
const M=90, full=A.reduce((s,_,i)=>s|BigInt((1<<V[i%5].length)-1)<<BigInt(3*i),0n);
let required=A.reduce((s,x,i)=>s|(1n<<BigInt(3*i+x)),0n);
for(const [i,x] of [[50,1],[10,0],[69,2]])required|=1n<<BigInt(3*i+x);
const P=[];for(let p=2;p<=3241;p++)if(P.every(q=>p%q))P.push(p);
function prep18(p,m,at=0){
 const D=Array.from({length:p},(_,r)=>{
 const o=blocks.map(b=>b.reduce((z,a,k)=>a.every(t=>(r+t)%p)?z|(1<<k):z,0));
 return o.every(Boolean)?o.filter((_,i)=>blocks[i].length>1):null;
 });
 const row=[];
 for(let r=0;r<p;r++){
  const B=Array.from({length:m},(_,j)=>D[(r+60060*j)%p]);if(!B.every(Boolean))continue;
  const keep=B.flat().reduce((s,x,i)=>s|BigInt(x)<<BigInt(3*(i+5*at)),0n);
  const range=A.slice(5*at,5*(at+m)).reduce((s,_,i)=>s|BigInt((1<<V[i%5].length)-1)<<BigInt(3*(i+5*at)),0n);
  row.push([r,range^keep]);
 }return row;
}
const out=P.filter(p=>p>13).map(p=>[p,prep18(p,18)]).filter(([,r])=>r.length);
const mince=R=>[...new Set(R)].filter((x,i,D)=>!D.some(y=>y!==x&&(y&x)===y));
function refine(Q,C=0n){
 for(;;){
   const R=Q.map(([p,x])=>[p,mince(x.map(z=>z&~C))]).filter(([,x])=>!x.includes(0n));
   const D=R.reduce((u,[p,x])=>u|x.reduce((a,b)=>a&b),0n);
   if(!D)return [R,C];
   C|=D;Q=R;
 }
}
const start=out.map(([p,R])=>[p,mince(R.filter(([,n])=>!(n&required)).map(x=>x[1]))]);
if(start.some(([,R])=>!R.length))throw Error("anchor");
const [Q0,C0]=refine(start);

const flips=[[50,1,677,0],[10,0,541,1],[69,2,593,1]];
const mask=(i)=>BigInt((1<<V[i%5].length)-1)<<BigInt(3*i);
const bit=(i,x)=>1n<<BigInt(3*i+x);
const pass=start.slice(), always=flips.reduce((b,[i,x])=>b|(mask(i)&~(bit(i,x)|bit(i,A[i]))),0n);
for(const [i,x,p,at] of flips){
 const R=prep18(p,17,at);
 const px=bit(i,x),pa=bit(i,A[i]);
 pass.push([p,mince(R.filter(([,n])=>!(n&(required&~px))).map(([,n])=>n&~px))]);
 for(const [r,n] of R){
  if(!(n&px)){
    const C=[];
    for(let j=0;j<M;j++)if(j!==i){
     const ok=mask(j)&~n;
     if(ok&&!(ok&required))C.push(ok);
    }
    if(!C.length)throw Error("anchor-off violated "+p+" "+r);
    pass.push([p,mince(C)]);
  }
 }
}
function solve18(Q,C){
 let best=0n,bits=-1,bestCuts=0n,cn=0,bestBitsCuts=0n;const seen=new Set;
 function scan(X,Y){
   cn++;[X,Y]=refine(X,Y);
   if(seen.has(Y))return;seen.add(Y);
   let v=1n,k=0;
   for(let j=0;j<M;j++){
    const u=Number((full&~Y)>>BigInt(3*j)&7n),n=(u&1)+((u>>1)&1)+((u>>2)&1);v*=BigInt(n);if(n>1)k++;
   }
   if(v<=best&&k<=bits)return;
   if(!X.length){if(v>best){best=v;bestCuts=Y;}if(k>bits){bits=k;bestBitsCuts=Y;} return;}
   X.sort((a,b)=>a[1].length-b[1].length);
   for(const x of X[0][1])scan(X.slice(1),Y|x);
 }
 scan(Q,C);
 const digits=x=>A.map((_,i)=>Number((full&~x)>>BigInt(3*i)&7n));
 const v=digits(bestCuts);return {vol:best.toString(),bits,cn,v,bitV:digits(bestBitsCuts),shape:[1,2,3,4,5,6,7].map(k=>v.filter(x=>x===k).length)};
}

const raw=solve18(start,0n), gated=solve18(pass,always);
if(out.length!==355 || raw.bits!==54 || gated.bits!==51 ||
   raw.vol!=="17748888853923495936" || gated.vol!=="657366253849018368")throw Error("frontier");
const region=gated.v.reduce((s,x,i)=>s|BigInt(x)<<BigInt(3*i),0n);
if((region&required)!==required)throw Error("lost anchor");
if(out.some(([,R])=>!R.some(([,n])=>!(n&region))))throw Error("long phase");
for(const [i,x,p,at] of flips){
 const on=(region&~mask(i))|bit(i,A[i]), off=(region&~mask(i))|bit(i,x);
 const R=prep18(p,17,at);
 if(!R.some(([,n])=>!(n&on)))throw Error("pass phase");
 if(R.some(([,n])=>A.slice(5*at,5*(at+17)).every((_,j)=>{
  const m=mask(j+5*at);return (off & ~n & m)!==0n;
 })))throw Error("off layer");
}
console.log(raw,gated);

```
