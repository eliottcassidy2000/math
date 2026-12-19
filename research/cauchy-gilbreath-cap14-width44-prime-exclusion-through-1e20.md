# No width-44 cap-14 tape through starting value 10^20

The [sharp admissible-width census](https://github.com/eliottcassidy2000/abstract-structures/blob/78efa105bb572c313478014cb711575a13c44ca8/abstract-concepts/gilbreath-cap-fourteen-exact-forty-five-admissible-width-ceiling.md) gives 148 distinct ordered width-44 half-gap words when ordinary gaps are at most 14 and at most two exceed 8. None of their 45-mark patterns occurs on primes through starting value **10^20**, even allowing interlopers. Together with the upper bound on admissible width, this gives at most **43 consecutive gaps** in this model up to that starting height. This does not claim 43 is attained, give an all-height bound, or constrain Gilbreath's uncapped wall.

The residue wheel through 53 has modulus 32,589,158,477,190,044,730. Across the 148 words it gives 21,219,400 word/residue classes and 65,110,809 bounded word/start pairs above 997. Divisibility by primes through 997 rejects all of them. Check starts through 997 separately by trial division, since a required value equal to a sieve prime is not composite. This extends the [width-45 prime exclusion](https://github.com/eliottcassidy2000/math/blob/9ab877f71a67922f1ace22ec304f1c49f1f12768/research/riemann-gilbreath-cap14-width45-prime-exclusion.md) one width lower, at the stated height.

The generation uses Euclid's fill-and-delete method: filling with wheel units never increases the number of gaps above 8, since a gap at most 14 cannot contain two subgaps above 8. At every later prime, keep a container if it omits some residue, otherwise delete each residue class in turn and take capped maximal windows. Any admissible marked subset survives along one of those branches. Finally enumerate all 44-gap subsets and deduplicate by normalized word. Primes above 45 cannot be covered by 45 marks.

## Exact JavaScript replay

```js
function words44(){
function run(min=35,B=2){
let P=2,R=[1];for(const p of [3,5,7,11,13,17,19]){const S=[];for(let k=0;k<p;k++)for(const r of R){const v=k*P+r;if(v%p)S.push(v);}P*=p;R=S;}
const D=R.map((q,i)=>(R[i+1]??R[0]+P)-q), n=D.length;
let W=new Set;let r=0,b=0;
for(let l=0;l<n;l++){while(D[r%n]<=14&&b+Number(D[r%n]>8)<=B){b+=Number(D[r%n]>8);r++;}if(r-l>=min){let w="";for(let i=l;i<r;i++)w+=D[i%n]/2;W.add(w);}if(l===r)r++;else b-=Number(D[l%n]>8);}
function report(p){let mx=0;for(const w of W)mx=Math.max(mx,w.length);return [p,W.size,mx,[...W].filter(w=>w.length===mx).slice(0,4)];}
function win(A,V){let i=0,b=0;for(let j=1;j<A.length;j++){const d=A[j]-A[j-1];if(d>14){if(j-i-1>=min)add(A,i,j,V);i=j;b=0;continue;}b+=Number(d>8);if(b>B){if(j-i-1>=min)add(A,i,j,V);while(b>B){b-=Number(A[i+1]-A[i]>8);i++;}}}if(A.length-i-1>=min)add(A,i,A.length,V);}
function add(A,i,j,V){let w="";for(let k=i+1;k<j;k++)w+=(A[k]-A[k-1])/2;V.add(w);}
const reports=[report(19)];
for(const p of [23,29,31,37,41,43,47]){
 const V=new Set;
 for(const w of W){let a=[0],mask=0n;
 for(const x of w)a.push(a.at(-1)+2*+x);
 for(const x of a)mask|=1n<<BigInt(x%p);
 if(mask!==((1n<<BigInt(p))-1n)){V.add(w);continue;}
 for(let k=0;k<p;k++)win(a.filter(x=>x%p!==k),V);
 }
 W=V;reports.push(report(p));
}
return {reports,terminal:[...W]};
}
const W=run(44).terminal;
const Z=new Set;
function go(A,i,left,w,k){
 if(!left){Z.add(w);return;}
 for(let j=i+1;j<A.length&&A[j]-A[i]<=14;j++){
  const d=A[j]-A[i],b=k+Number(d>8);
  if(A.length-j>=left&&b<=2)go(A,j,left-1,w+d/2,b);
 }
}
for(const w of W)if(w.length>=44){
 const A=[0];for(const c of w)A.push(A.at(-1)+2*Number(c));
 for(let i=0;i<A.length-44;i++)go(A,i,44,"",0);
}
return [...Z].sort();
}
const W=words44(), P=[];
for(let p=2;p<=997;p++)if(!P.some(q=>p%q===0))P.push(p);
const L=10n**20n;
const trial=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;};
let checks=0,classes=0,small=0,survive=0;
for(const w of W){
 const O=[0];for(const c of w)O.push(O.at(-1)+2* +c);
 for(let n=2;n<=997;n++)if(O.every(h=>trial(n+h)))small++;
 const A=P.map(p=>{const b=new Uint8Array(p).fill(1);for(const h of O)b[(p-h%p)%p]=0;return b;});
 let M=1n,U=[0n],j=0;
 for(;P[j]<=53;j++){
  const p=P[j],q=BigInt(p),step=Number(M%q),offs=Array.from({length:p},(_,k)=>BigInt(k)*M),N=[];
  for(const x of U){let v=Number(x%q);for(let i=0;i<p;i++){
   if(A[j][v])N.push(x+offs[i]);v+=step;if(v>=p)v-=p;
  }}
  U=N;M*=q;
 }
 classes+=U.length;
 const B=P.slice(j).map((p,i)=>({p,P:BigInt(p),s:Number(M%BigInt(p)),a:A[j+i]}));
 for(const r of U){
  const z=B.slice(0,12).map(p=>Number(r%p.P));
  const stop=Number((L-r)/M);
  tries:for(let k=0;k<=stop;k++){
   if(k===0&&r<=997n)continue;checks++;
   for(let i=0;i<12;i++){
    const v=B[i];if(!v.a[(z[i]+k*v.s)%v.p])continue tries;
   }
   const n=r+BigInt(k)*M;
   for(let i=12;i<B.length;i++){const v=B[i];if(!v.a[Number(n%v.P)])continue tries;}
   survive++;
  }
 }
}
if(String([W.length,classes,checks,small,survive])!=="148,21219400,65110809,0,0")throw Error("census");
```
