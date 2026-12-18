# One lower inverse sign and the seven endpoint-anchored wheel phases

Start from the [lightest fragmented driver](https://github.com/eliottcassidy2000/abstract-structures/blob/a97dd6b67db8626db6586d033a042a38e07fe49a/abstract-concepts/gilbreath-minimum-fragmentation-signed-inverse-prime-wheel.md), (2^d+1,2^(d−1),…,2), and allow arbitrary signs at the top of each inverse column. The original 14-phase wheel is reproduced if only one end of the initial gap is screened. Screen *both* labels of that gap, and the 1155-wheel phases for d≥61 are exactly
```
0,1,47,51,52,57,58 mod 60.
```
Allowing at most one additional lower plus does **not** rescue any phase. The 53 rejected phases have no surviving states by inverse move 52, even before requiring positive half-gaps. This is a wheel classification, not a claim about consecutive-prime realizations.

## The extra register and the initial endpoint

At any inverse move, the previous column's row r is current row r plus or minus current row r+1. Rows start at 0 for the half-gap. If the only lower plus is at row r≥2, the next move at row r−1 subtracts 3 times a power of two from 2 times that power. It is negative, so that sign is impossible without another lower plus. If the flip is at row 1 at inverse move j, its added amount is C=2^(d−j), and row 1 retains this same excess until it disappears. Thus the top increments are ±2^(d−l) on moves l≤j, and ±(2^(d−l)+C) thereafter. The residue memory needs only one additional frozen register C mod M; the phase controls the remaining power of two.

The initial h=2^d+1 is already the last half-gap. If x is its left label, the right label is x+2h. Both must be units modulo M before starting the inverse walk, which then replaces x by x−2h_new. Odd lifts of x modulo 2M can be made arbitrarily large, so label positivity creates no extra restriction once every half-gap is positive.

For the no-flip model every sign word keeps the half-gaps positive. The second block ends in the same reachable set as the first on each of the seven phases, and hence extends to every allowed length. For the single-flip exclusion, keep an unflipped set and a separate set for each recorded C. At each step move the old flipped sets using D+C, then activate a new set from the unflipped continuation with C=D. Activating even on the last move only enlarges the model and cannot invalidate the exclusion. At d=61 a genuine positive inverse with one lower flip at move 58 survives; it sits in an already allowed phase.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function wheel(d,M,flip,strict=true){
 const P=Array.from({length:d+1},(_,e)=>1n<<BigInt(e)), U=BigInt(M), h=P[d]+1n;
 const mod=x=>Number((x%U+U)%U), allowed=Array.from({length:M},(_,x)=>gcd(x,M)===1);
 const hm=mod(h), all=new Map();
 for(let x=0;x<M;x++)if(allowed[x]&&(!strict||allowed[(x+2*hm)%M])) all.set(x*M+hm,[h,BigInt(x),""]);
 let B=all;
 const C=flip?P[d-flip]:0n;
 for(let j=1;j<d&&B.size;j++){
  const D=P[d-j]+(flip&&j>flip?C:0n), T=new Map(), dm=mod(D);
  for(const [key,[h,x,w]] of B){
   const q=key%M,z=(key-q)/M;
   for(const s of [-1,1]){
    const v=h+BigInt(s)*D;if(v<=0n)continue;
    const u=(q+s*dm+M)%M,y=(z+2*(M-u))%M;if(!allowed[y])continue;
    const code=y*M+u;
    if(!T.has(code)||T.get(code)[0]<v)T.set(code,[v,x,w+(s>0?"+":"-")]);
   }
  }
  B=T;
 }
 return B.size?[B.size,...B.values().next().value]:null;
}
function period1155(){
 const M=1155,P=60;let two=[1];while(two.length<P)two.push(2*two.at(-1)%M);
 const ok=Array.from({length:M},(_,a)=>gcd(a,M)===1);
 const out=[];
 for(let phase=0;phase<P;phase++){
  const h=(two[phase]+1)%M;
  let A=new Set();for(let x=0;x<M;x++)if(ok[x]&&ok[(x+2*h)%M])A.add(x*M+h);
  const seen=new Set();
  for(let block=0;block<20;block++){
   if(!A.size){out.push([phase,0,block]);break;}
   const key=[...A].sort((a,b)=>a-b).join();
   if(seen.has(key)){out.push([phase,1,block]);break;}
   seen.add(key);
   for(let j=1;j<=P;j++){
    const D=two[(phase-j+P)%P], B=new Set();
    for(const z of A){
     const t=z%M,x=(z-t)/M;
     for(const s of [-1,1]){const u=(t+s*D+M)%M,y=(x+2*(M-u))%M;if(ok[y])B.add(y*M+u);}
    }
    A=B;
   }
  }
 }
 if(out.length!==P)throw Error(out.length);
 return out;
}
function allPhaseSingleFlip(){
 const M=1155,P=60;let two=[1];while(two.length<P)two.push(2*two.at(-1)%M);
 const ok=Array.from({length:M},(_,a)=>gcd(a,M)===1);
 function move(A,D){let B=new Set();for(const z of A){const h=z%M,x=(z-h)/M;
 for(const s of [-1,1]){const u=(h+s*D+M)%M,y=(x+2*(M-u))%M;if(ok[y])B.add(y*M+u);}
 }return B;}
 const stats=[];
 for(let phase=0;phase<P;phase++){
 let h=(two[phase]+1)%M,A=new Set(), pools=[], died=null, ends=[];
 for(let x=0;x<M;x++)if(ok[x]&&ok[(x+2*h)%M])A.add(x*M+h);
 for(let j=1;j<=240;j++){
 const D=two[(phase-(j%P)+P)%P];
 pools=pools.map(([C,S])=>[C,move(S,(C+D)%M)]).filter(a=>a[1].size);
 if((j+1)%P===phase&&j>=60)ends.push([j,A.size,pools.length]);
 A=move(A,D);if(A.size)pools.push([D,A]);
 if(!pools.length&&!A.size){died=j;break;}
 }
 stats.push([phase,died,ends]);
 }
 return stats;
}
const expected="0,1,47,51,52,57,58";
if(String(period1155().filter(x=>x[1]).map(x=>x[0]))!==expected)throw Error("base");
const Z=allPhaseSingleFlip();
if(String(Z.filter(x=>!x[1]).map(x=>x[0]))!==expected ||
   Math.max(...Z.filter(x=>x[1]).map(x=>x[1]))!==52)throw Error("flips");
if(!wheel(61,1155,58))throw Error("positive witness");
```
