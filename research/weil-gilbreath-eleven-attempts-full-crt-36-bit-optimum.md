# Eleven adaptive prime-site attempts cost exactly 36 bits with full CRT

Complete the adaptive side of the [19-site full-CRT fixed bound](https://github.com/eliottcassidy2000/math/blob/5a0de6b97d4fd2e031f6a9bb24bce8b57d2a5ba1/research/weil-gilbreath-nineteen-sites-full-crt-68-bit-optimum.md). On the finite hundred-panel actual-transcript test, count full attempted residue widths including one announced physical-site erasure, allow arbitrary integer moduli and all joint CRT consistency, and do not supply interior-gap facts. The exact least worst-case width with at most **11 attempts is 36 bits**. [Hadamard's strategy](https://github.com/eliottcassidy2000/math/blob/e86235c4f1a6f8dfac0115e7100c1372c4e8c318/research/hadamard-gilbreath-allow-one-more-site-save-attempted-bits.md) attains it with individual vetoes; the point here is a lower bound even with joint phase conflicts.

## Lower bound

Eight disjoint isolated components need a retained report costing at least two bits each. Follow the actual replies and place the single erasure on the overlap component. A total budget of 35 or less would therefore give it at most three attempts and 19 bits. A report modulo 2 alone is dispensable, since every candidate has the same parity; any remaining report costs at least two bits.

If the first report A suffices by itself, it costs at least 15 bits (the [single common-site optimum](https://github.com/eliottcassidy2000/math/blob/e32fc400e8f095df87afce9eb1f477f3310ad2cc/research/weil-gilbreath-hundred-panels-nine-physical-anchors-crt.md)). Erasing it leaves at most four bits, too little for one sufficient report or any certifying pair. If A is erased in the ordinary case, the retained continuation must either be a single sufficient report at another site, or a certifying pair that avoids A's site. If A is retained, its next report B must form a certifying pair with A, and an erasure of B must have a distinct spare C that also pairs with A. If a proposed second report does not certify with A, it can be omitted in favor of the third report on the actual successful branch: on an erasure of that second report the eventual third must already certify with A. Such redundant probes cannot improve the cost in this planted-transcript model.

Enumerate certifying pairs of sum width at most 17. This covers both branches since each already attempts A. In a sorted pair the smaller width is at most eight and the larger at most fifteen, so the search is complete even without an imposed modulus ceiling. Include shared prime powers: two individually legal reports veto a rival precisely if their requested phases disagree modulo the gcd. Factors of two of valuation one are redundant because phase differences are even. The replay finds 5,628 pairs; the cheapest costs ten bits. Build the neighbor sets of each possible A. The least cost after A is erased is the minimum of a certifying pair avoiding its site and the best single-site substitute (width 15 except when A sits at 435679, where it is 18). If A survives, sum the widths of its cheapest partners at two distinct sites. For none of the 2,013 represented first reports does its own width plus the larger branch cost fit 19.

## Attainment

Try the cheaper mod-3 prime anchor in each isolated component, with a distinct spare of at most six bits if it is erased. On the overlap, start at 435679 mod 19. If erased, use 435763 mod 3 and 435733 mod 7871; if retained, use 435733 mod 31, with 435763 mod 141 as the spare. All retained pairs pass the independent-veto replay, hence also certify with full CRT. The overlap's clean cost is ten bits and its worst is twenty. Since the erasure strikes at most one component, the worst total is max(16+20,16+6+10)=36. This is the finite prime-site model, not the hybrid interior observer or an infinite Gilbreath certificate.

The [frieze compatibility atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/precision-simplex-cycle-frieze-gluing.md) supplies the phase-consistency distinction, [Erdős's ten-attempt argument](https://github.com/eliottcassidy2000/math/blob/5213208371f40c4ed8e4dfe92bd4c54d8117bfff/research/erdos-gilbreath-hundred-panels-adaptive-physical-erasure.md) the erased-first branch, and [Lagrange's sharp-cap analysis](https://github.com/eliottcassidy2000/math/blob/14c2f632f766a0cd3105661358e48075d6fa9f2e/research/lagrange-gilbreath-bit-cost-at-middle-modulus-frontiers.md) the separate maximum-modulus objective.

## Exact replay

Take G from the [18-site fixture](https://github.com/eliottcassidy2000/math/blob/0354be047fd1660b81d7229950d938bd9e826e7b/research/weil-gilbreath-hundred-panels-one-erased-physical-anchor.md) through its definition.
```js
const pairs=function(G,B){
G=G.filter(o=>o.p===435817||o.p===435859);
const X=[...new Set(G.flatMap(o=>o.S))].sort((a,b)=>a-b), R=G.flatMap(o=>o.C.map(z=>({S:o.S,z})));
const ALL=(1n<<146n)-1n, bit=R.map((_,i)=>1n<<BigInt(i));
const MAX=2**(B-2),SM=2**Math.floor(B/2);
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
  const a=width[m],max=2**(B-a);if(2*a>B)continue;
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
const solve=function(Z,B){
 const {X,pairs,inspected}=Z;const bank=new Map;
 const bw=m=>Math.ceil(Math.log2(m));
 function add(i,m,j,n){const key=`${i}:${m}`;if(!bank.has(key))bank.set(key,{i,m,other:new Map});const O=bank.get(key).other;if(!O.has(j)||bw(n)<bw(O.get(j)))O.set(j,n);}
 for(const [i,m,j,n] of pairs){add(i,m,j,n);add(j,n,i,m);}
 const P=pairs.slice().sort((a,b)=>a[4]-b[4]), out=[];
 for(const {i,m,other} of bank.values()){
   const partners=[...other].sort((a,b)=>bw(a[1])-bw(b[1]));if(partners.length<2)continue;
   const share=P.find(z=>z[0]!==i&&z[2]!==i);
   const no=Math.min(X[i]===435679?18:15,share?.[4]??Infinity);
   const yes=bw(partners[0][1])+bw(partners[1][1]);
   const w=bw(m)+Math.max(no,yes);
   if(w<=B)out.push([X[i],m,w,no,yes]);
 }
 return [inspected,pairs.length,P[0][4],bank.size,out];
};
const out=solve(pairs(G,17),19);
if(String(out.slice(0,4))!=="1068069,5628,10,2013"||out[4].length)
 throw Error("adaptive CRT optimum changed");
```
