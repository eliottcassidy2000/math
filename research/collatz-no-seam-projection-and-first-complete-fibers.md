# The unmarked Collatz seam class: exact projection and first complete fibers

Keep the genuine shared-seed length-(32,32) pair, an exact initial ascent rung k≥7, and a branch e≡0 or 5 modulo 8. A seed is **unmarked** if it has no common three-seam window anywhere in that initial ascent. The [raw window census](https://github.com/eliottcassidy2000/math/blob/5e3f99b8953523720819ba726a90204115b8afca/research/collatz-three-signed-seams-exact-period-and-dry-runs.md) and [fixed-exponent prefix counts](https://github.com/eliottcassidy2000/math/blob/c02094bbb5e690ead47660e46be8b64ff1f5dbd1/research/collatz-three-seam-fixed-exponent-census.md) describe the marked set. Here the question is whether a prime veto can distinguish its complement without switching seeds.

**Exact projection.** An exponent read modulo m cannot force the seed to be marked unless **91·179 = 16,289 divides m**. More precisely, if this divisibility fails, every read compatible with the fixed rung, branch, shared integrality class and a prescribed 3-adic exponent class has an unmarked lift. That lift can be chosen with no triple window even on the entire infinite modular schedule. The same applies to a collection of reads if their least common multiple lacks 16,289. This last proviso matters: 181 and 359 already have projective Pell periods 91 and 179, respectively, and jointly can carry the required address. No **single prime below 293,201** has the requisite clock divisibility; at 293,201 the projective period is 146,601=9·16,289. This detects whether it is possible to distinguish the eventual complement, not whether that prime actually eliminates a third-join tape.

**Exact finite-rung price at the minimal modulus.** For the least possible modulus 16,289 and a fixed branch:

| e mod 8 | First rung when some e mod 16,289 forces a triple window | Exactly the first successful residues |
| --- | ---: | --- |
| 0 | 9,356,856 | 7,785; 11,007; 12,153; 15,375 |
| 5 | 9,356,695 | 3,696; 15,526 |

Thus for any smaller rung on that branch, every residue modulo 16,289 still has an unmarked lift. A larger modulus with other clock factors can remove that flexibility earlier. This sharpens the bookkeeping for landings 4 and 5; it does not exclude additional joins.

## Projection proof

Inside either branch the odd exponent addresses are modulo 23, 91, 5, and 179, pairwise coprime. The integrality modulus is 14,755,320,498 = 2·3·1523·1614721, and the exact rung uses a power of two, so neither interferes with these four odd addresses. A 3-adic exponent restriction likewise does not interfere. For each partial read retain *the same exponent*: impose compatibility on each factor by CRT, rather than choosing independently a new exponent for each modular test.

At 47 every exponent address has exactly one eligible window of one sign. At 25 each address has exactly one window of **each** sign. Therefore neither can veto an all-time unsigned triple. At 727 only 33 of 91 addresses on branch 0, and 26 of 91 on branch 5, are eligible. Every class modulo 7 and every class modulo 13 contains a missing address. At 359, 177 of 179 addresses are eligible, with 87 passing plus and 90 passing minus. The two sets are disjoint; two addresses pass neither. Eligibility at 727 and 359 is sufficient for an eventual triple because the four *window* periods are coprime and 25 accepts either sign from 359. It follows that if m does not fix both of the full 91 and 179 addresses, one can choose a missing address and preserve every part of the read. The square read at any prime p other than 2 and 3 is periodic under the projective Pell unit; its period divides p−1 or p+1 according as 6 is a square or nonsquare. The prime scan only needs the candidates ±1 mod 16,289 and computes the unit's exact order up to sign.

## Finite-rung proof

Fix admissible addresses modulo 91 and 179. They give unique window classes modulo 121 and 179. The sign from 179, together with the exponent branch, also fixes the window modulo 4: as the address modulo 5 varies, the mod-25 read uses each of the five lifts modulo 20 of that same class. Combine these three windows into b modulo D=121·179·4=86,636. The free mod-47 address gives one of twelve allowed window residues w modulo 23. For each w the eventual first window on an individual fixed seed has the form b+Dt with t≡(w−b)D⁻¹ mod 23 and 0≤t<115. All five lifts of t occur as the mod-5 address runs through its choices. The latest of these first windows is b+D(92+((w−b)D⁻¹ mod 23)). Maximize over w, then minimize over the linked residue modulo 16,289. A window i lies inside the ascent exactly when k≥i+4 (and k≥7). The replay also checks the last admissible fibers to become fully marked.

## Replay

```js
const P=14755320499n,J=3n**20n,K=92064214136n;
const m=(a,p)=>(a%p+p)%p;
function inv(a,n){
 let b=n,u=1n,v=0n;a=m(a,n);
 while(b){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}
 if(a!==1n)throw Error('not invertible');return m(u,n);
}
function gcd(a,b){return b?gcd(b,a%b):a;}
function crt([a,n],[b,p]){
 const g=gcd(n,p);if((b-a)%g)throw Error('incompatible');
 const t=p/g===1n?0n:m((b-a)/g*inv(n/g,p/g),p/g);
 return [m(a+n*t,n*(p/g)),n*(p/g)];
}

const spec=[[47n,23,23],[727n,728,121],[25n,20,20],[359n,179,179]];
function table([p,E,W]){
 const f=inv(64n,p),G=9n*inv(8n,p)%p,c=39n*f%p,ip=inv(P,p);
 const rows=Array.from({length:W},()=>[[],[]]);let u=1n,v=1n,z=1n;
 for(let i=0;i<W;i++){if(i&&z===1n)throw Error('short window period');z=z*G%p;}
 if(z!==1n)throw Error('bad window period');
 for(let e=0;e<E;e++){
  if(e&&u===1n&&v===1n)throw Error('short clock period');
  const B=m((8n*J*v*v+K)*ip,p);let z=m(9n*f*B,p);
  for(let i=0;i<W;i++,z=z*G%p){if(z===c)rows[i][0].push(e);if(z===m(-c,p))rows[i][1].push(e);}
  [u,v]=[(5n*u+12n*v)%p,(2n*u+5n*v)%p];
 }
 if(u!==1n||v!==1n)throw Error('bad clock period');return rows;
}
const rows=spec.map(table);


function a(x,msg){if(!x)throw Error(msg);}
let census=[];
for(const c of [0,5]){
 function hits(j){
  const step=j===1?8:j===2?4:1,d=spec[j][1]/step,out=Array.from({length:d},()=>[-1,-1]);
  for(let i=0;i<rows[j].length;i++)for(let sign=0;sign<2;sign++)for(const e of rows[j][i][sign]) if(e%step===c%step){a(out[e%d][sign]===-1,'repeated window');out[e%d][sign]=i;}
  return out;
 }
 const [e23,e91,e5,e179]=[0,1,2,3].map(hits);
 const accepted=q=>q.some(i=>i>=0);
 a(e23.every(accepted)&&e23.every(q=>q.filter(i=>i>=0).length===1),'23 cover');
 a(e179.filter(accepted).length===177&&e179.every(q=>q.filter(i=>i>=0).length<=1),'179 cover');
 a(e91.filter(accepted).length===(c===0?33:26)&&e91.every(q=>q.filter(i=>i>=0).length<=1),'91 cover');
 for(const d of [7,13])for(let t=0;t<d;t++)a(e91.some((q,i)=>i%d===t&&!accepted(q)),'short cylinder');
 const loc=[0,1].map(s=>[...new Set(e5.map(q=>q[s]))]);
 a(loc.every(v=>v.length===5&&Math.min(...v)>=0&&v.every(i=>i%4===v[0]%4)),'25 cover');
 const w23=[...new Set(e23.flat().filter(i=>i>=0))];
 let best=1e9,B=[], max=-1,W=[];
 const D=121*179*4,inv23=Number(inv(BigInt(D),23n));
 for(let b=0;b<91;b++)for(let d=0;d<179;d++){
  if(!accepted(e91[b])||!accepted(e179[d]))continue;
  const j=e91[b].find(i=>i>=0),s=e179[d][0]<0?1:0,l=e179[d][s];
  const base=Number([[BigInt(j),121n],[BigInt(l),179n],[BigInt(loc[s][0]%4),4n]].reduce(crt)[0]);
  const t=Math.max(...w23.map(x=>((x-base)*inv23%23+23)%23));
  const last=base+D*(92+t);
  if(last<best){best=last;B=[];}if(last===best)B.push([b,d,base,t,Number(crt([BigInt(b),91n],[BigInt(d),179n])[0])]);
  if(last>max){max=last;W=[];}if(last===max)W.push([b,d]);
 }
 census.push([c,best,best+4,B,max,max+4,W]);
}
const expected=[[0,9356852,9356856,[[50,88,164,16,7785],[50,160,164,16,12153],[87,88,164,16,11007],[87,160,164,16,15375]],9963062,9963066,[[50,117],[50,131],[87,117],[87,131]]],[5,9356691,9356695,[[56,116,3,16,3696],[56,132,3,16,15526]],9962967,9962971,[[78,25],[78,44]]]];
a(JSON.stringify(census)===JSON.stringify(expected),'rung census');
function isprime(p){if(p<2)return false;for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;}
function pow(x,n,p){let z=1n;x=BigInt(x);for(;n;n>>=1n,x=x*x%p)if(n&1n)z=z*x%p;return z;}
function projectiveOrder(p,D){
 let x=1,y=0;for(let k=1;k<=D;k++){
 [x,y]=[(5*x+12*y)%p,(2*x+5*y)%p];
 if(!y&&(x===1||x===p-1))return k;
 }throw Error('invalid order bound');
}
let first;
for(let t=1;t<=18&&!first;t++)for(const sign of [-1,1]){
 const p=16289*t+sign;if(!isprime(p))continue;
 const D=pow(6,BigInt((p-1)/2),BigInt(p))===1n?p-1:p+1;
 if(D%16289)continue;
 const o=projectiveOrder(p,D);
 if(o%16289===0){first=[p,o];break;}
}
a(JSON.stringify(first)==='[293201,146601]','first fully linked prime');
a(projectiveOrder(181,182)===91&&projectiveOrder(359,358)===179,'two-prime bank');
console.log(census,first);


```
