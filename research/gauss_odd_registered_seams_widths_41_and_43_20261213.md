# Odd double seams at widths 41 and 43

This extends the [rainbow and unit-pairing proof through 39](https://github.com/eliottcassidy2000/math/blob/7c4eb8bea7da84e0e77fa4a4bacb9b0d11913948/research/gauss_odd_registered_seams_rainbow_crown_and_unit_pairing_20261213.md) in the same model. At widths 41 and 43, every seam that moves at least (n−1)/2 names admits (n−1)/2 named path layers. The smaller supports cannot achieve that layer count by the edge budget. The two new widths have respectively **44,093** and **62,634** constructive cycle-type certificates, bringing the cumulative checked positive count to **202,575**. We use the same certificate verifier and cache the pairing graph by width.

```js
function* partitions(n,min=1){if(!n){yield [];return;}for(let j=min;j<=n;j++)for(const z of partitions(n-j,j))yield [j,...z];}
function fromType(v){const p=[];let offset=0;for(const l of v){for(let j=0;j<l;j++)p.push(offset+(j+1)%l);offset+=l;}return p;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const tables=new Map();
function finder(p,L,seed=0xc0ffee){
 const n=p.length,k=n>>1, f=Array.from({length:n},(_,i)=>i);
 const rand=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;};
 if(!tables.has(n))tables.set(n,Array.from({length:n},(_,d)=>Array.from({length:n-1},(_,i)=>i+1).filter(e=>e!==d&&gcd(Math.abs(d-e),n)===1)));
 const targets=tables.get(n);
 for(let a=0;a<L;a++){
  const hit=new Set();for(let i=0;i<n;i++)if(p[i]!==i)hit.add((f[p[i]]-f[i]+n)%n);
  if(hit.size>=k){
    const left=[...hit].slice(0,k), slots=new Set(left), R=new Array(n).fill(-1);
    function visit(d,S){for(const e of targets[d])if(!slots.has(e)&&!S.has(e)){
       S.add(e);if(R[e]===-1||visit(R[e],S)){R[e]=d;return true;}
    }return false;}
    if(left.every(d=>visit(d,new Set())))return [a,f,R.flatMap((d,e)=>d>=0?[[d,e]]:[])];
  }
  for(let j=n-1;j>0;j--){const i=rand()%(j+1);[f[i],f[j]]=[f[j],f[i]];}
 }
 return null;
}

const claims=[44093,62634];
const A=(v,m)=>{if(!v)throw Error(m);};
for(let h=0;h<claims.length;h++){
 const n=2*h+41,k=n>>1;let got=0;
 for(const type of partitions(n)){
  const p=fromType(type),m=p.filter((x,i)=>x!==i).length;
  if(m<k)continue;
  const w=finder(p,10000); A(w,"no certificate: "+type);
  const [,f,P]=w, H=new Set();
  A(new Set(f).size===n&&f.every(x=>0<=x&&x<n),"labels");
  for(let i=0;i<n;i++)if(p[i]!==i)H.add((f[p[i]]-f[i]+n)%n);
  A(P.length===k&&new Set(P.flat()).size===n-1&&P.flat().every(d=>1<=d&&d<n),"partition");
  for(const [a,b] of P) A(gcd(Math.abs(a-b),n)===1&&(H.has(a)||H.has(b)),"uncut cycle");
  got++;
 }
 A(got===claims[h],"incorrect total");
 console.log(n,got);
}

```
