# The cap-seven fourteen-run's two cheapest guard banks fail through 10^22

For the unique wheel-extremal fourteen-transition cap-seven half-gap word 37651545154515673, the [minimum greatest prime and minimum modulus guards](https://github.com/eliottcassidy2000/math/blob/2b0304315096325766ec2a9d51d7e08b52e53fd5/research/gauss-gilbreath-cap-seven-minimum-guard-modulus.md) both fail to produce any selected-prime occurrence with start at most 10^22. This extends [the minimum-modulus check through 10^19](https://github.com/eliottcassidy2000/math/blob/fce14ae8cb8daae43e04edfe8657dd671fa96e98/research/lagrange-cap-seven-minimum-modulus-guards-height-1e19.md) and separately checks all cutoff-43 phases at the new height. The word is palindromic, so reverse is the **same set of starts**, not a second sample.

| Bank | Modulus | Guard classes | Starts checked | Survivors through p≤5000 | Final survivors |
|---|---:|---:|---:|---:|---:|
| All primes up to 43 | 13,082,761,331,670,030 | 20 | 15,287,293 | 7 | 0 |
| Minimum modulus | 520,169,805,385,230 | 2 | 38,448,983 | 10 | 0 |

The selected address at an unremoved lift has a failed base-two Fermat congruence; no Fermat pass is treated as proof of primality. The two minimum-modulus residues are 185235067383167 and 334934738001917. The 20 cutoff-43 phases really are 20 distinct residues, not alternative descriptions of the same progression. The full modulus in that bank exceeds 2^53; prototypes converting it to a Number would not give an exact check. The replay does CRT recombination and every reduction of the modulus and residue with BigInts, using ordinary exact integers only for the bounded lift index, small prime residues and counters.

This uses the earlier [two-bank signed height replay](https://github.com/eliottcassidy2000/math/blob/410152bdca1093aa5c76b5b9b3fb88a7a5d86b77/research/weil-gilbreath-cap-seven-two-cheapest-guard-banks-height-1e19.md) and the [named guard census](https://github.com/eliottcassidy2000/math/blob/7fd1cb3eb35e19ae22064941457d76fd53ad6d0e/research/shannon-gilbreath-cap-seven-exact-guard-spectrum.md). Other admissible phases are outside the proof. No uniform Gilbreath bound follows.

```js
const Z=[0,6,20,32,42,44,54,62,72,74,84,92,102,104,114,126,140,146],A=[3,5,7,11,13,17,19,23,29,31,37,41,43],B=[3,5,7,11,13,17,19,23,29,37,41,53];
function phases(Z,B){
 const H=Array.from({length:Z.at(-1)/2-1},(_,i)=>2*i+2).filter(a=>!Z.includes(a));
 const options=B.map(p=>Array.from({length:p},(_,a)=>a).filter(a=>Z.every(x=>(a+x)%p)));
 const R=H.filter(h=>options.every((A,j)=>A.length!==1||(h+A[0])%B[j]));
 const U=(1<<R.length)-1;
 const W=options.map((A,j)=>A.map(a=>[a,R.reduce((s,h,k)=>s|(!((h+a)%B[j])?1<<k:0),0)]));
 const suffix=Array(B.length+1).fill(0);for(let j=B.length-1;j>=0;j--)suffix[j]=W[j].reduce((s,x)=>s|x[1],suffix[j+1]);const miss=new Set(),E=[];
 function visit(j,s,n,M){
   if(j===B.length){if(s!==U)return false;E.push(n);return true;}
   if((s|suffix[j])!==U)return false;
   const key=j*2**R.length+s;if(miss.has(key))return false;
   let found=false;const p=B[j];for(const [r,m] of W[j]){let x=n;while(x%BigInt(p)!==BigInt(r))x+=M;if(visit(j+1,s|m,x,M*BigInt(p)))found=true;}
   if(!found)miss.add(key);return found;
 }
 visit(0,0,1n,2n);return E.sort((a,b)=>a<b?-1:a>b?1:0);
}
function scan(Z,E,X,mod,Pmax=5000){
 const M=mod, MM=Number(M), P=[];for(let p=3;p<=Pmax;p++){let ok=true;for(let d=2;d*d<=p;d++)if(p%d===0){ok=false;break;}if(ok&&Number(M%BigInt(p)))P.push(p);}
 function inv(a,p){let x=1,y=0,b=p;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1)throw Error("nonunit");return (x%p+p)%p;}
 function pow(b,e,n){let x=1n;while(e){if(e&1n)x=x*b%n;b=b*b%n;e>>=1n;}return x;}
 const sums=[];for(let rev of [false,true]){
 const m=Z.at(-1), T=rev?Z.map(x=>m-x).reverse():Z,S=rev?E.map(x=>(M-(x+BigInt(m))%M)%M).sort((a,b)=>a<b?-1:a>b?1:0):E;
 const wheel=P.map(p=>[p,inv(Number(M%BigInt(p)),p),[...new Set(T.map(a=>a%p))]]);
 const Q={rev,total:0,finite:0,fermat:0,unknown:[],maxP:0,maxF:0,example:null,byPhase:[]};
 for(const a of S){
  if(BigInt(a)>X)continue;
  const K=1+Number((X-BigInt(a))/M),live=new Uint16Array(K);
  for(let i=0;i<wheel.length;i++){
   const [p,s,R]=wheel[i];const phase=Number(a%BigInt(p));
   for(const o of R){let k=((p-(phase+o)%p)*s)%p;for(;k<K;k+=p)if(!live[k])live[k]=i+1;}
  }
  let ct=0;for(let k=0;k<K;k++){const j=live[k];Q.total++;if(j){Q.finite++;Q.maxP=Math.max(Q.maxP,P[j-1]);continue;}
   ct++;const n=BigInt(a)+BigInt(k)*M;let witness;
   for(let b of [2n,3n,5n,7n,11n,13n,17n]){for(let o of T){let v=n+BigInt(o);if(v>b&&pow(b,v-1n,v)!==1n){witness=[String(n),o,Number(b),String(pow(b,v-1n,v))];break;}}if(witness)break;}
   if(witness){Q.fermat++;if(!Q.example)Q.example=witness;Q.maxF=Math.max(Q.maxF,witness[2]);}else Q.unknown.push(String(n));
  }
  Q.byPhase.push([String(a),K,ct]);
 }
 sums.push(Q);
 }
 return sums;
}
const X=10n**22n;const expected=[[15287293,7,4909,2,0],[38448983,10,4679,2,0]];
for(const [j,P] of [A,B].entries()){
 const M=P.reduce((x,p)=>x*BigInt(p),2n),E=phases(Z,P);
 if(E.length!==[20,2][j])throw Error("phase count");
 if(E.some(n=>n<=5000n)||Z.some((x,i)=>x!==Z.at(-1)-Z[Z.length-1-i]))throw Error("scope");
 const R=scan(Z,E,X,M);
 for(const q of R){const row=[q.total,q.fermat,q.maxP,q.maxF,q.unknown.length];
  if(JSON.stringify(row)!==JSON.stringify(expected[j]))throw Error(JSON.stringify(row));}
 console.log(M.toString(),E.map(String),expected[j]);
}

```
