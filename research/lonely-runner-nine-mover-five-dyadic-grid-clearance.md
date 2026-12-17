# A fifth dyadic grid clears the sharp nine-mover family

Take fifteen moving integer speeds and separation threshold 1/16. Suppose no speed is divisible by 32, exactly nine speeds have valuation 0 or 1, and **at most three** speeds have valuation 2. Then one of the odd-numerator grids over **32, 64, 128, 256, 512** always contains a lonely time. If the first four grids all fail, the fifth has **at least five** lonely numerator pairs up to sign, and five is sharp.

This advances the [four-grid classification](https://github.com/eliottcassidy2000/math/blob/29c53d5fb7270ce49c273b0812af473ba4968a28/research/lonely-runner-four-dyadic-grids-nine-movers-three-sheet-repairs.md), not the unrestricted conjecture. It avoids the [fixed-grid exhaustion fallacy](https://github.com/eliottcassidy2000/math/blob/9fd8a883f6e42a681be8f0acd75d7ab846a61f71/research/heraclitus-lonely-runner-crt-mask-winding-smith-kleene.md) by proving uniform clearance for a specified valuation profile, not by assuming denominators must eventually work.

## Reduction and exact lower bound

Failure on the first four grids forces exactly three valuation-two speeds, exactly three valuation-three speeds, and the mixed low-mover orbit. Up to independent signs and common odd dilation modulo 128, its first twelve speeds reduce to

    1,11,15,27,28,29,44,46,51,52,55,57.

Common odd dilation lifts to a unit modulo 512, preserving the number of successful numerator pairs on every grid in the bank. At /256 the three remaining speeds repair one sign class modulo 32 each. For each of the six successful 12-speed lifts mod 256, the three repairs are fixed up to independent signs mod 256: write each as 8 times the inverse of the class that it must kill mod 32. Thus there are six marked 15-coordinate seed rows for this test. There is no need to quotient these six further by common dilations.

At the last step each coordinate has two lifts; the whole speed tuple is assembled before the bad-time masks are joined by OR. The replay checks all 196,608 marked choices. The minima by seed are **5, 5, 7, 7, 5, 5**. Twelve marked choices attain five before any further symmetry quotient. For a direct example use

    129,245,241,27,100,29,84,46,51,180,73,57,216,248,24

which blocks all four earlier grids. Its complete list of successful numerators modulo sign on the fifth grid is **13, 47, 59, 137, 197**. The final assertion checks that example directly with integer distances, independently of the packed bit masks.

## Exact replay

```js
const base=[1,11,15,27,28,29,44,46,51,52,55,57];
const mod=(v,m)=>((v%m)+m)%m;
const canonical=(v,m)=>Math.min(mod(v,m),mod(-v,m));
const inv=(a,m)=>{for(let i=1;i<m;i+=2)if(a*i%m===1)return i;throw Error("inv");};
function safe(V,a,m){return V.every(v=>16*canonical(v*a,m)>=m);}
function seed(){
 const W=[];
 for(let mask=0;mask<4096;mask++){
  const V=base.map((v,i)=>v+128*(mask>>i&1)),H=new Set();
  for(let a=1;a<128;a+=2)if(safe(V,a,256))H.add(canonical(a,32));
  if(H.size===3)W.push([...V,...[...H].map(a=>8*inv(a,32))].map(v=>canonical(v,256)));
 }
 return W;
}
function step(B,m){
 const words=m/128,A=Array.from({length:m/2},(_,i)=>i*2+1).slice(0,m/4);
 const M=Array.from({length:m},(_,v)=>{
   const b=new Uint32Array(words);A.forEach((a,j)=>{if(16*canonical(v*a,m)<m)b[j>>5]|=1<<(j&31);});return b;
 });
 const examples=[];const L=[],H=Array(m/4+1).fill(0), details=[];
 for(const V of B){
   let mn=m/4,ct=0;
   for(let mask=0;mask<32768;mask++){
     const b=new Uint32Array(words);
     for(let i=0;i<15;i++){const t=M[V[i]+(m/2)*(mask>>i&1)];for(let k=0;k<words;k++)b[k]|=t[k];}
     let n=0;for(let v of b)for(let x=(~v)>>>0;x;x=(x&(x-1))>>>0)n++;
     if(n<mn){mn=n;examples.push({n,W:V.map((v,i)=>canonical(v+(m/2)*(mask>>i&1),m))});}H[n]++;
     if(!n){ct++;L.push(V.map((v,i)=>canonical(v+(m/2)*(mask>>i&1),m)));}
   }
   details.push([mn,ct]);
 }
 return {L,details,examples,hist:H.map((n,i)=>[i,n]).filter(x=>x[1])};
}
const B=seed(), r=step(B,512);
if(B.length!==6||r.L.length||JSON.stringify(r.details)!=="[[5,0],[5,0],[7,0],[7,0],[5,0],[5,0]]")throw Error("fifth");
if(r.hist[0].join()!=="5,12"||r.hist.reduce((s,a)=>s+a[1],0)!==196608)throw Error("hist");
const W=r.examples.find(e=>e.n===5).W;
for(const m of [32,64,128,256])for(let a=1;a<m;a+=2)if(safe(W,a,m))throw Error("earlier surviving time");
const R=Array.from({length:128},(_,i)=>2*i+1).filter(a=>safe(W,a,512));
if(R.length!==5)throw Error("independent minimum check");
console.log(W,R);
```
