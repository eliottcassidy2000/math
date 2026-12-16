# Two raw-square Collatz joins are excluded through length 31

Extending the [length-30 shared-seed scan](collatz-shared-seed-two-raw-square-joins-ternary-separation.md), keep the same hypotheses: k≥7, m≡1 (mod 8), B=8^k m and n=B−5, on the positive shortcut rail. At the first and second landings require two fresh positive smaller rivals, each with a raw square sum with its own landing. The first inverse edge must be even, so it differs from the marked incoming odd edge. With both inverse lengths at most 31, no pair exists in any ternary lane.

The compiler checks exact affine reverse tapes; it enforces a necessary square test for each raw sum and then matches the same B, rather than independent seeds. For length 31 it leaves precisely three tape pairs compatible on the ternary seed:
- Lengths (31,28) with B=446827478 mod 3^19.
- Lengths (31,21) with the same B cylinder.
- Lengths (29,31) with B=419002277 mod 3^19.

If B=R+3^19 u, the integer affine forms below represent 2 times the first raw sum, and 4 times the second, respectively.
```
(31,28):  5634268049 u + 2166075210 ; 11265659571 u + 4331044554
(31,21):  5634268049 u + 2166075210 ; 15046824627 u + 5784700618
(29,31):  5097397137 u + 1837642423 ; 12607836851 u + 4545201245
```
The last pair fails modulo 3: the first raw sum is 2 modulo 3. For the first pair, the two raw forms are unit-nonsquare multiples of one another modulo 43, so simultaneous squares force both to be zero there. If both were squares they would then both be zero modulo 43². But the determinant of the two affine forms has 43-adic valuation exactly one, so this is impossible. The second pair fails by the same test at 41. Scaling the forms by 2 and 4 is accounted for in the ratio, whose respective residues are 2 and 30. Both are nonsquares at the indicated primes. No bound on the size of the common seed is needed.

## Exhaustive scan and earlier pruning

The second landing is scanned first. Keep both a trie of all live prefixes and a bank of its terminating roots. While scanning the first landing, abandon a subtree if its seed residue has neither a second-landing descendant nor a second-landing ancestor. Each subsequent odd inverse step can only refine the ternary residue, and an even inverse step leaves it unchanged, so this pruning is exact. To bound height, the hypothetical all-odd inverse continuation is minimal: (2x−1)/3≤2x for x≥0, and the maps are increasing. Prune only if the resulting affine lower bound has slope at least one and is no smaller than B−5 at the baseline 2^21. If it passes there, that lower path stays positive. In particular the constant in the t-more-steps lower bound is 2^t(b+d)−3^t d for a current numerator aB+b and denominator d. A viable reverse tape must have integral final value; a denominator with negative 3-valuation cannot be repaired by subsequent inverse steps. The recorded ternary cylinders therefore include every genuinely legal smaller rival.

At length 32 the same trie leaves 21 compatible pairs before the joint square tests. The replay establishes the length-31 theorem, not a length-32 exclusion or the existence of a pair. No assumption of square m, a particular k, or bounded seed height is made.

```js
const mod=(x,p)=>(x%p+p)%p;
function pw(x,n,p){let r=1n;for(;n;n>>=1n,x=x*x%p)if(n%2n)r=r*x%p;return r}
const cache=new Map;
function factors(n){
 if(cache.has(n))return cache.get(n);
 let m=n,out=[];
 for(let p=3n;p*p<=m;p+=2n)if(m%p===0n){let e=0;while(m%p===0n){m/=p;e++}out.push([p,e]);}
 if(m>1n)out.push([m,1]);cache.set(n,out);return out;
}
function guard(w,j){
 const q=2n**BigInt(j),D=w.d/q,C=(w.b-BigInt(w.z)*w.d)/q;
 if(!C)throw Error("zero shadow needs its own precision");
 let c=C,v=0;while(c%2n===0n){c/=2n;v++}if(v>=17)throw Error("precision");
 if(v%2||mod(c*D,8n)!==1n)return 2n;
 for(const [p,e] of factors(2n**BigInt(w.l)+3n**BigInt(w.h))){
  let v=0,c=C;while(v<e&&c%p===0n){v++;c/=p;}
  if(v!==e&&(v%2||pw(mod(c*D,p),(p-1n)/2n,p)!==1n))return p;
 }
 return 0n;
}
function scans(z,j,L,accept,can){
 const B0=2097152n, T=Array.from({length:L+1},(_,i)=>2n**BigInt(i)), P=Array.from({length:L+1},(_,i)=>3n**BigInt(i)),q=2n**BigInt(j), p=3n**BigInt(j);
 const GG=P[j], iv=new Map(), a=T.map(x=>p*x/q);
 const ap=T.map((x,l)=>p*T[L]/q),mul=(x,y)=>x*y;let count=0,visited=0;
 const mp=(x,m)=>(x%m+m)%m;
 function inv(a,m){let [x,y,c,d]=[a,m,1n,0n];while(y){let q=x/y;[x,y,c,d]=[y,x%y,d,c-q*d]}return mp(c,m);}
 function res(b,h,l){const r=P[h-j],key=l*100+h;
 let coeff=iv.get(key);if(coeff===undefined){coeff=inv((a[l]/GG)%r,r);iv.set(key,coeff);}
 return [r,mp((-b/GG)*coeff,r)];}
 function walk(l,h,b,w,oldR,oldr){
  visited++;if(l>1&&b%P[Math.min(j,h)])return;
  let R=oldR,r=oldr;
  if(can&&h>j&&r===null){[r,R]=res(b,h,l);if(!can(r,R))return;}
  const d=P[h], A=a[l];
  if(A<d||(A-d)*B0+b+5n*d<0n){
   if(h>j){const obj={l,w,h,z,a:A*q,b:b*q,d:d*q};
    if(!guard(obj,j)){if(r===null)[r,R]=res(b,h,l);count++;accept({...obj,r,R});}}
  }else{
    const k=L-l, D=T[k],dn=P[h+k]??d*P[k],an=A*D;
    if(an>=dn&&(an-dn)*B0+D*(b+d)+4n*dn>=0n)return;
  }
  if(l===L)return;
  walk(l+1,h,2n*b,w+"0",R,r);
  walk(l+1,h+1,2n*b-d,w+"1",null,null);
 }
 // At j=2 the first coefficient is half-integral. Start with its two length-two children.
 if(j===2){
  walk(2,0,-4n*BigInt(z),"00",null,null);
  walk(2,1,-4n*BigInt(z)-1n,"01",null,null);
 }else walk(1,0,-2n*BigInt(z),"0",null,null);
 return {count,visited};
}
function index(Y){
 const G=new Map,R=new Map(), put=(m,k,v)=>{let a=m.get(k);if(a)a.push(v);else m.set(k,[v]);};
 for(const b of Y){put(G,b.r+":"+b.R,b);for(let q=b.r;q>1n;q/=3n)put(R,q+":"+b.R%q,b);}
 return {can(r,u){if(R.has(r+":"+u))return true;for(let p=r/3n;p>1n;p/=3n)if(G.has(p+":"+u%p))return true;return false;},hits(r,u){let z=(R.get(r+":"+u)??[]).slice();for(let p=r/3n;p>1n;p/=3n)z.push(...(G.get(p+":"+u%p)??[]));return z;}};
}
function run(L){const Y=[],out=[];let cy=scans(10,2,L,x=>Y.push(x),null),I=index(Y);
 let cx=scans(7,1,L,a=>{for(const b of I.hits(a.r,a.R))out.push([a,b]);},I.can);return {cy,cx,out};}
function forms(pair){const b=pair[0].r>pair[1].r?pair[0]:pair[1], R=b.R,M=b.r;
return pair.map((x,i)=>{const q=2n**BigInt(i+1),P=3n**BigInt(x.h),u=x.a+3n**BigInt(i+1)*P,v=x.b-BigInt(x.z)*x.d;if(u*M%P||(u*R+v)%P)throw Error("form");return[u*M/P,(u*R+v)/P,q];});}
function obstruction(pair){
 const [[A,C,q],[B,D,r]]=forms(pair),J=A*D-B*C;
 for(const p of [3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n,53n,59n,61n,67n,71n,73n,79n,83n,89n,97n,101n,103n,107n,109n,113n]){
  if(A%p===0n&&pw(mod(C*q,p),(p-1n)/2n,p)===p-1n)return [p,"first_constant"];
  if(B%p===0n&&pw(mod(D*r,p),(p-1n)/2n,p)===p-1n)return [p,"second_constant"];
  if(A%p!==0n&&B%p!==0n&&J%p===0n&&J%(p*p)!==0n&&pw(mod(B*q*A*r,p),(p-1n)/2n,p)===p-1n)return[p,"determinant_once"];
  if(A%p===0n&&B%p===0n&&C%p===0n&&A%(p*p)===0n&&C%(p*p)!==0n)return[p,"first_vary_square"];
 }
 return null;
}
const lo=run(30), hi=run(31);
if(lo.out.length!==0 || hi.out.length!==3)throw Error("bad counts");
const stop=hi.out.map(o=>obstruction(o)?.[0]?.toString());
if(String(stop)!=="43,41,3")throw Error(stop);
const end=run(32);
if(end.out.length!==21)throw Error("length32");

```
