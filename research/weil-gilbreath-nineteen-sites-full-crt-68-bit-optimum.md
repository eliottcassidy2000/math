# Nineteen fixed sites cost exactly 68 bits even with full CRT consistency

[The independent-veto optimum](https://github.com/eliottcassidy2000/math/blob/2def067e2ee5d467622e6d700b8dba8654335c42/research/weil-gilbreath-middle-bits-exact-for-independent-vetoes.md) allowed a report to reject a tape only on its own. [Gauss](https://github.com/eliottcassidy2000/math/blob/d46f1b9bf860aafdddf369ce2ff21c8698b67287/research/gauss-gilbreath-nineteen-site-full-consistency-exact-eight-banks.md) keeps full CRT consistency but optimizes the maximum modulus. With **all integer moduli, no imposed modulus ceiling, and full pairwise CRT compatibility**, the 19-site fixed optimum for one erased site is **68 charged bits**. This does not close the analogous adaptive bit bound.

At 19 sites, either the overlap has three sites and the eight isolated components cost at least 40 bits, or the overlap has two sites (requiring 33 bits) and the isolated sites cost at least 38. For the first case the overlap needs a triangle in the exact two-report certification graph. [Hadamard's 28-bit overlap triangle](https://github.com/eliottcassidy2000/math/blob/e86235c4f1a6f8dfac0115e7100c1372c4e8c318/research/hadamard-gilbreath-allow-one-more-site-save-attempted-bits.md) provides the upper bound; it is left to rule out a 27-bit triangle.

## Exhaust the two cheapest reports, then solve forced divisibility

Write widths a≤b≤c. At total width ≤27 the two cheaper reports have a≤9 and b≤floor((27−a)/2). Enumerate them with full residue masks, not only radicals: a rival is rejected if a report forces a zero at a candidate location, or two supplied phases differ modulo the gcd of the moduli. In the former test prime powers do not add to a single report, but they do appear in the gcd test. Differences between candidate phases at two named sites are even; moduli with exactly one factor of two can therefore be halved without loss. A report of modulus 2 alone adds no information and cannot participate in any successful triangle under this width (the remaining two reports would each have to certify the overlap on their own, which costs 33). The enumeration leaves 3,427 certifying cheap pairs; the cheapest costs 10 bits. Thus the last report's modulus would be at most 2¹⁷, below all candidate coordinates. Discarding improper prime factors in the factor catalog is safe for this comparison.

Fix a surviving pair and a location h for the third report. For each existing report m and each rival it does not individually veto, the third modulus must be divisible by at least one of:
1. a prime that vetoes that rival at h;
2. a prime power q dividing m but not the difference of the two proposed phases, if both sites occur in that rival's panel.

At a single prime it suffices in item 2 to keep the smallest such power. Starting at modulus 1, choose an unsatisfied obligation and branch by taking the lcm with each of its allowed factors. This is exhaustive: any solution extending the current modulus must contain one of these factors. Superset obligations can be dropped. The finite replay finds **no third report** within the width allowance. Because any retained set after one erasure is a pair, no higher CRT obstruction or inference is omitted. Indices not belonging to a panel do not impose phase information on it.

Compare the [frieze compatibility archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/precision-simplex-cycle-frieze-gluing.md) (joint phase versus individual restrictions), [Shannon's modulus frontier](https://github.com/eliottcassidy2000/math/blob/c4dedc3b209103cb6d05b69ce7afda05319842c1/research/shannon-gilbreath-hundred-panels-site-modulus-erasure-frontier.md) (different cost object), and the [whole-site staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/9958b77024c4d5def7661ca4641605a0a24e05ce/abstract-concepts/gilbreath-all-whole-site-erasures-and-modulus-tiers.md) (disjoint support lower bounds). This certifies the fixed finite bit budget, not the prime-2 wall.

## Replay

Use G from the [18-site fixture](https://github.com/eliottcassidy2000/math/blob/0354be047fd1660b81d7229950d938bd9e826e7b/research/weil-gilbreath-hundred-panels-one-erased-physical-anchor.md) through its definition.
```js
const cheap=function(G,B){
G=G.filter(o=>o.p===435817||o.p===435859);
const X=[...new Set(G.flatMap(o=>o.S))].sort((a,b)=>a-b), R=G.flatMap(o=>o.C.map(z=>({S:o.S,z})));
const ALL=(1n<<146n)-1n, bit=R.map((_,i)=>1n<<BigInt(i));
const MAX=2**Math.floor((B-2)/2),SM=2**Math.floor(B/3);
const A=X.map(x=>R.map(r=>r.S.includes(x)?x-r.z[r.S.indexOf(x)]:null));
const indices=[...Array(X.length).keys()];
const fac=(n)=>{const start=n,r=[];for(let q=3;q*q<=n;q+=2)if(n%q===0){r.push(q);while(n%q===0)n/=q;}if(n>1&&n<start)r.push(n);return r;};
const unary=A.map((row,i)=>{const map=new Map;for(let k=0;k<R.length;k++)if(row[k]!==null)for(const p of new Set(R[k].z.flatMap(z=>fac(row[k]+z))))map.set(p,(map.get(p)??0n)|bit[k]);return map;});
const V=unary.map(me=>{const u=Array(MAX+1).fill(0n);for(const [p,b] of me)for(let m=p;m<=MAX;m+=p)u[m]|=b;return u;});
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
const gc=Array.from({length:SM+1},(_,i)=>Uint16Array.from({length:MAX+1},(_,j)=>gcd(i,j)));
const width=Array.from({length:MAX+1},(_,m)=>Math.ceil(Math.log2(m)));
const ix=R.findIndex(x=>x.z.join()===[0,4,10,12,18,24,34,60,64,78,82,88,90,94,102,124,150,172,174,180,192,204,210,220,258].join());
const modreg=m=>m%4!==2;
const pairs=[];let inspected=0;
for(let i of indices)for(let j of indices)if(i!==j){
 const dd=R.map((_,k)=>A[i][k]===null||A[j][k]===null?0:A[i][k]-A[j][k]);
 const F=Array(SM+1).fill(0n);
 for(let g=2;g<=SM;g++)for(let k=0;k<R.length;k++)if(dd[k]%g!==0)F[g]|=bit[k];
 // Pivot = the rival with fewest inexpensive ways for either site to separate it.
 let k0=ix>=0?ix:0, min=Infinity;
 for(let k=0;k<R.length;k++){
  if(dd[k]!==0)continue;
  const count=(site)=>[...unary[site]].filter(([p,b])=>p<=MAX&&(b&bit[k])).reduce((s,[p])=>s+1/p,0);
  const q=count(i)+count(j);if(q<min){min=q;k0=k;}
 }
 const pos=bit[k0],J=[];
 for(let m=3;m<=MAX;m++)if(modreg(m)&&(V[j][m]&pos))J.push(m);
 for(let m=3;m<=SM;m++)if(modreg(m)){
  const a=width[m],max=2**Math.floor((B-a)/2);if(3*a>B)continue;
  const is=!!(V[i][m]&pos);
  // If the pivot difference is zero and left cannot veto it, only right solo vetoes matter.
  const simple=dd[k0]===0&&!is;
  const test=n=>{if(width[n]<a||(width[n]===a&&(n<m||(n===m&&j<i))))return;
    inspected++;
    if((V[i][m]|V[j][n]|F[gc[m][n]])===ALL)pairs.push([i,m,j,n,a+width[n]]);
  };
  if(simple){for(const n of J){if(n>max)break;test(n);}}
  else for(let n=3;n<=max;n++)if(modreg(n))test(n);
 }
}
return {X, V, A, R, unary, bit, pairs, inspected};
};
const finish=function(Z,B,exportPairs){
const{X,V,A,R,unary,bit,pairs,inspected}=Z;
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
const powers=m=>{const F=[];for(let q=2;q*q<=m;q++)if(m%q===0){const a=[];let t=q;while(m%q===0){a.push(t);t*=q;m/=q;}F.push(a);}if(m>1)F.push([m]);return F;};
const components=unary.map(M=>R.map((_,k)=>[...M].filter(([p,b])=>b&bit[k]).map(([p])=>p)));
const powerCache=new Map;
function choices(k,a,m,h){
 if(A[h][k]===null||A[a][k]===null)return [];
 const d=A[h][k]-A[a][k];if(!d)return [];
 if(!powerCache.has(m))powerCache.set(m,powers(m));
 return powerCache.get(m).map(L=>L.find(t=>d%t!==0)).filter(Boolean);
}
let wins=[], count=0;
for(const [i,m,j,n,g] of pairs)for(let h=0;h<X.length;h++)if(h!==i&&h!==j){
 const cap=2**(B-g),L=[];let ok=true;
 for(const [a,q] of [[i,m],[j,n]]){for(let k=0;k<R.length;k++)if(!(V[a][q]&bit[k])){
     const C=[...new Set([...components[h][k],...choices(k,a,q,h)])].filter(v=>v<=cap).sort((a,b)=>a-b);
     if(!C.length){ok=false;break;}L.push(C);
   }if(!ok)break;}
 if(!ok)continue;count++;
 const E=[];for(const e of L.sort((a,b)=>a.length-b.length)){if(!E.some(t=>t.every(v=>e.includes(v))))E.push(e);}
 let best=Infinity;const seen=new Set;
 function branch(m){if(m>cap||m>=best||seen.has(m))return;seen.add(m);const v=E.find(e=>!e.some(q=>m%q===0));if(!v){best=m;return;}for(const q of v)branch(m/gcd(m,q)*q);}
 branch(1);
 if(best<Infinity)wins.push([[X[i],m],[X[j],n],[X[h],best]]);
}
return {inspected,pairs:pairs.length,count,wins};
};
const z=cheap(G,27);
if(Math.min(...z.pairs.map(p=>p[4]))!==10)throw Error("third modulus cap");
const o=finish(z,27);
if(o.inspected!==712227||o.pairs!==3427||o.count!==65113||o.wins.length)
 throw Error("full CRT frontier changed");
```
