# The complete third price on the six-chunk shift–ceiling frontier

At each exact breakpoint of the [shift–ceiling frontier](https://github.com/eliottcassidy2000/math/blob/c81fe1953b87f37f369174e9446cab5becd02322/research/gilbreath-six-chunk-shift-ceiling-pareto-frontier.md), minimize the number of selected prime labels among all shift sets that attain that ceiling. Count each shift set and prime bank as a distinct pair. The [four left endpoints](https://github.com/eliottcassidy2000/math/blob/f29655d2d6e150faefeb44d94dde98ef5d5ce6ac/research/gilbreath-six-chunk-shift-first-banks-all-erasure-corners.md) are part of the same computation. This is not the whole three-dimensional Pareto frontier at nonminimal ceilings; it is the third price at every breakpoint of the stated two-coordinate frontier. It concerns the fixed 62 words only.

Extra shifts do not always decrease the third price because the best ceiling also decreases. With one erasure, seven shifts at ceiling 73 need 13 labels; eight at ceiling 71 need 14. With three erasures and six shifts at ceiling 2293 there are two shift sets: their exact label minima are 58 and 60. The counts below are exact, even when large.

## 0 erasures

| Shifts | Best ceiling | Labels at that ceiling | Optimal shift–bank pairs |
|---:|---:|---:|---:|
| 2 | 5209 | 23 | 128 |
| 3 | 173 | 19 | 12 |
| 4 | 61 | 10 | 1 |
| 5 | 41 | 7 | 2 |
| 6 | 31 | 6 | 2 |
| 7 | 23 | 4 | 2 |
| 8 | 19 | 3 | 4 |

## 1 erasures

| Shifts | Best ceiling | Labels at that ceiling | Optimal shift–bank pairs |
|---:|---:|---:|---:|
| 2 | 211906789 | 68 | 6501323243520000 |
| 3 | 15959 | 43 | 1492992 |
| 4 | 593 | 28 | 5184 |
| 5 | 229 | 21 | 68 |
| 6 | 83 | 15 | 1 |
| 7 | 73 | 13 | 1 |
| 8 | 71 | 14 | 1 |
| 9 | 53 | 10 | 2 |
| 10 | 41 | 8 | 2 |
| 11 | 37 | 7 | 9 |
| 12 | 31 | 6 | 10 |

## 2 erasures

| Shifts | Best ceiling | Labels at that ceiling | Optimal shift–bank pairs |
|---:|---:|---:|---:|
| 3 | 15394087 | 89 | 70998577643520000000 |
| 4 | 38329 | 55 | 15876000000 |
| 5 | 1831 | 51 | 79488 |
| 6 | 421 | 31 | 12 |
| 7 | 271 | 26 | 13 |
| 8 | 149 | 20 | 11 |
| 9 | 89 | 17 | 1 |
| 10 | 73 | 14 | 1 |

## 3 erasures

| Shifts | Best ceiling | Labels at that ceiling | Optimal shift–bank pairs |
|---:|---:|---:|---:|
| 3 | 1523266429 | 140 | 125406234494160076800000000000000 |
| 4 | 797897 | 102 | 1327353495552000000000000 |
| 5 | 23887 | 93 | 181398528000000000 |
| 6 | 2293 | 58 | 3000 |
| 7 | 677 | 49 | 14412 |
| 8 | 467 | 31 | 9 |
| 9 | 383 | 27 | 16 |
| 10 | 163 | 24 | 26 |
| 11 | 149 | 20 | 41 |
| 12 | 97 | 17 | 1 |
| 13 | 83 | 16 | 1 |
| 15 | 79 | 15 | 2 |

## Exact dynamic count

After compulsory labels have been propagated as in the [corner proof](https://github.com/eliottcassidy2000/math/blob/f29655d2d6e150faefeb44d94dde98ef5d5ce6ac/research/gilbreath-six-chunk-shift-first-banks-all-erasure-corners.md), group shared labels by the identical set of currently unfinished words they hit. If a group with multiplicity m contributes j labels, multiply the number of completions by binom(m,j). It never helps to choose more labels from one group than the greatest deficit it currently touches. A group can become private after some words finish; add its multiplicity to that word's private supply. Exactly filled supplies force every incident label, and independent incidence components solve separately. The bitsets represent only eligible labels, not the truth of primality for unmarked terms.

This exact optional replay replaces the branch solver in the corner proof. Use its initialization R,D,F just after forcing labels (F supplied as an array). For each breakpoint get all attaining shift sets by the [shift–ceiling scan](https://github.com/eliottcassidy2000/math/blob/c81fe1953b87f37f369174e9446cab5becd02322/research/gilbreath-six-chunk-shift-ceiling-pareto-frontier.md), keeping every u with the optimal cap. Compute fast(R,D,F) for each, take the lowest min and add count over ties. The 4-shift/797897 computation used 119529 recursive visits and 30742 dynamic component splits.
```js

function fast(R,D,F,LIMIT=Infinity){
const fs=new Set(F),row=R.map((_,i)=>i).filter(i=>D[i]),B=row.map((_,j)=>1n<<BigInt(j)),n=row.length, mem=new Map();let nodes=0,splitCount=0;
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
const slots=new Map();for(let i=0;i<n;i++)for(const p of R[row[i]])if(!fs.has(p))slots.set(p,(slots.get(p)||0n)|B[i]);
const binom=(n,r)=>{if(r>n)return 0n;let a=1n;for(let i=1;i<=r;i++)a=a*BigInt(n-i+1)/BigInt(i);return a};
function go(d,v,A){
 if(++nodes>LIMIT)throw Error("limit");
 const I=d.map((x,i)=>x?i:-1).filter(x=>x>=0);if(!I.length)return [0,1n];
 let M=0n;for(const i of I)M|=B[i];
 const g=new Map();v=v.slice();const adj=Array(n).fill(0),by=Array.from({length:n},()=>[]);for(const [x,m] of A){const y=M&x;if(!y)continue;if((y&(y-1n))===0n){const j=I.find(i=>B[i]===y);v[j]+=m;}else g.set(y,(g.get(y)||0)+m);}
 A=[...g].sort((a,b)=>a[0]<b[0]?-1:1);
 for(let j=0;j<A.length;j++){const [m,t]=A[j];for(const i of I)if(m&B[i]){adj[i]+=t;by[i].push(j)}}
 if(!A.length){let b=0,c=1n;for(const i of I){b+=d[i];c*=binom(v[i],d[i]);}return c?[b,c]:[Infinity,0n];}
 for(const i of I)if(d[i]>v[i]+adj[i])return [Infinity,0n];
 const key=I.map(i=>i+','+d[i]+','+v[i]).join(';')+'/'+A.map(z=>z.join(',')).join(';');
 if(mem.has(key))return mem.get(key);
 if(I.some(i=>d[i]===v[i]+adj[i]&&adj[i])){
  const i=I.find(i=>d[i]===v[i]+adj[i]&&adj[i]),j=by[i][0],z=A[j],dd=d.slice();
  for(const h of I)if(z[0]&B[h])dd[h]=Math.max(0,dd[h]-z[1]);
  const [b,c]=go(dd,v,A.filter((_,l)=>l!==j));const r=[b+z[1],c];mem.set(key,r);return r;
 }
 let todo=I.slice(),cc=[];while(todo.length){const L=[todo.shift()];let mask=0n;
  for(let i=0;i<L.length;i++){mask|=B[L[i]];for(const j of by[L[i]])mask|=A[j][0];const g=todo.filter(t=>mask&B[t]);L.push(...g);todo=todo.filter(t=>!(mask&B[t]));}
  cc.push([L,mask]);}
 if(cc.length>1){splitCount++;let z=0,c=1n;for(const [L,q] of cc){const [b,p]=go(d.map((x,i)=>q&B[i]?x:0),v,A.filter(z=>z[0]&q));z+=b;c*=p;if(!c)break;}const r=[z,c];mem.set(key,r);return r;}
 let bestJ=-1,score=-1;
 for(let j=0;j<A.length;j++){const [m,t]=A[j];let s=0;for(const i of I)if(m&B[i])s+=1+d[i]/(v[i]+adj[i]);s+=Math.log(1+t)*.09;if(s>score){score=s;bestJ=j;}}
 const [m,t]=A[bestJ],rest=A.filter((_,j)=>j!==bestJ),members=I.filter(i=>m&B[i]);let best=Infinity,count=0n;
 for(let j=Math.min(t,Math.max(...members.map(i=>d[i])));j>=0;j--){const dd=d.slice();for(const i of members)dd[i]=Math.max(0,dd[i]-j);const [b,c]=go(dd,v,rest);if(!c)continue;if(b+j<best){best=b+j;count=0n;}if(b+j===best)count+=binom(t,j)*c;}
 const r=[best,count];mem.set(key,r);return r;
}
const [b,c]=go(row.map(i=>D[i]),Array(n).fill(0),[...slots.values()].map(m=>[m,1]));return {min:b+F.length,count:c.toString(),nodes,splitCount};
}
```
