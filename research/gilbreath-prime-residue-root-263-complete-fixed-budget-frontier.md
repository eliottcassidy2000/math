# The complete fixed-read modulus frontier at the collar after 263

The safe prime candidates are 269,271,277,281,283,293,307,311,313,317. With one wrong report and no erasures, every prime needs three distinct reports whose moduli contain it. The [prior pair-only and four-read results](https://github.com/eliottcassidy2000/math/blob/20ce0518ca7cbc2cf7918871bdff5249b8c55c16/research/gilbreath-prime-residue-fixed-cap-cover-and-pair-thresholds.md) settle 4 reads and 15–30 reads. The intervening exact thresholds are:

| Fixed reads | Least largest modulus |
|---:|---:|
| 4 | 45800101693029355471 |
| 5 | 617920078156817 |
| 6 | 2116680152261 |
| 7 | 1662552162659 |
| 8 | 6770932019 |
| 9 | 5797147177 |
| 10 | 25848479 |
| 11 | 24196819 |
| 12 | 22027871 |
| 13 | 21093827 |
| 14 | 20484619 |
| 15 | 88013 |

Three fixed reads require the three smallest distinct full multiples of the product of all ten primes, hence cap 3·∏p. Fewer than three reads are impossible. Together these thresholds give the complete frontier. As before, four adaptive reads can work already at cap 1585.

## Reduction beyond pairs

For n safe primes, q required incidences and R reports, set h=floor((qn−1)/R) and t=qn−hR. In the aperture where each modulus has at most h+1 safe factors, all h-factor groups have at least q distinct available moduli, and each (h+1)-factor group has one, feasibility is exactly:
- choose t distinct (h+1)-sets with degrees between max(0,q−(R−t)) and q at every vertex;
- each chosen product is at most the cap.

Necessity: keep exactly q appearances at each prime, shrinking each report to its kept factors. There are at least t reports still of size h+1. Choose any t of them. Every safe prime appears at most R−t times outside the chosen reports, so the degree floor holds. Sufficiency: residual degrees sum to h(R−t), and no residual degree exceeds R−t. Lay out the residual copies consecutively by prime and assign them cyclically to R−t reports. Each report receives h different primes, since each block for one prime occupies at most one whole circuit. Repeat a group on distinct multiples if needed (at most q times); the given prime set has q below its least prime, so these multiples introduce no unwanted safe factors. The high-arity groups are already distinct.

At each reported cap and its predecessor, all the aperture conditions hold: the cap is less than the smallest (h+2)-factor product and twice the smallest (h+1)-factor product, while it exceeds q times the largest h-factor product. Lower-cap infeasibility follows by monotonicity. The proof also explains why simply taking the t smallest products can be wrong: their named degree loads may not allow completion.

## Exact replay

```js
const S=[269,271,277,281,283,293,307,311,313,317],n=S.length,q=3;
function threshold(r){
 const h=Math.floor((q*n-1)/r),t=q*n-h*r,L=Math.max(0,q-r+t),E=[];
 function comb(j,A,p){if(A.length===h+1){E.push({A,p});return;}for(let i=j;i<=n-(h+1-A.length);i++)comb(i+1,[...A,i],p*BigInt(S[i]));}
 comb(0,[],1n);E.sort((a,b)=>a.p<b.p?-1:1);
 if(E.at(-1).p>=2n*E[0].p)throw Error("multiplicity aperture "+r);
 function find(K){
 const Ed=E.slice(0,K).map(o=>o.A), memo=new Set(),cap=Array(n).fill(q);
 let visits=0;
 function dfs(open,need){
   ++visits;if(need===0)return cap.every((x,i)=>!(open>>i&1)||x<=q-L)?[]:null;
   const chosen=Ed.filter(a=>a.every(i=>(open>>i&1)&&cap[i]>0));
   if(chosen.length<need)return null;
   const N=Array.from({length:n},()=>[]);
   for(const e of chosen)for(const i of e)N[i].push(e);
   let tot=0,v=-1,min=Infinity,mandatory=0;
   for(let i=0;i<n;i++)if(open>>i&1){
     const req=Math.max(0,cap[i]-(q-L)), deg=Math.min(cap[i],N[i].length);
     if(req>deg)return null;
     mandatory+=req;tot+=deg;
     let k=N[i].length-5*req;if(k<min){min=k;v=i;}
   }
   if(tot<(h+1)*need||mandatory>(h+1)*need)return null;
   const key=[open,need,...cap].join("");if(memo.has(key))return null;
   let V=N[v],a=Math.min(cap[v],V.length,need), rem=tot-Math.min(cap[v],V.length);
   let lo=Math.max(0,cap[v]-(q-L),(h+1)*need-rem);
   let ans=null;
   function pick(pos,k,list){
     if(ans)return;
     if(!k){const M=dfs(open^(1<<v),need-list.length);if(M!==null)ans=[...list,...M];return;}
     for(let i=pos;i<=V.length-k&&!ans;i++){
       const e=V[i],other=e.filter(j=>j!==v);
       if(other.some(j=>cap[j]===0))continue;
       for(let j of other)cap[j]--;
       pick(i+1,k-1,[...list,e]);
       for(let j of other)cap[j]++;
     }
   }
   for(let k=a;k>=lo&&!ans;k--)pick(0,k,[]);
   if(!ans)memo.add(key);
   return ans;
 }
 const sol=dfs((1<<n)-1,t);return {sol,visits};
 }
 let lo=0,hi=E.length;while(hi-lo>1){let mid=(hi+lo)>>1;if(find(mid).sol)hi=mid;else lo=mid;}
 let yes=find(hi),no=find(lo);if(!yes.sol||no.sol)throw Error("binary "+r);return {r,h,t,L,j:hi,C:String(E[hi-1].p),yes,no};
}
const expected=[[4,"45800101693029355471"],[5,"617920078156817"],[6,"2116680152261"],[7,"1662552162659"],[8,"6770932019"],[9,"5797147177"],[10,"25848479"],[11,"24196819"],[12,"22027871"],[13,"21093827"],[14,"20484619"]];
for(const [r,C] of expected){
 const a=threshold(r),h=a.h,cap=BigInt(C),prod=T=>T.reduce((p,x)=>p*BigInt(x),1n);
 if(a.C!==C || a.no.sol || !a.yes.sol)throw Error("threshold");
 if(cap-1n<3n*prod(S.slice(-h)) || cap>=prod(S.slice(0,h+2)) || cap>=2n*prod(S.slice(0,h+1)))throw Error("aperture");
 const chosen=a.yes.sol, d=Array(n).fill(3);
 for(const T of chosen)for(const i of T)d[i]--;
 const rem=Array.from({length:r-chosen.length},()=>[]);
 let k=0;for(let i=0;i<n;i++)for(let j=0;j<d[i];j++){rem[k++%rem.length].push(i);}
 const count=new Map(),all=new Set();
 for(const T of [...chosen,...rem]){
   if(new Set(T).size!==T.length)throw Error("repeated factor");
   const p=prod(T.map(i=>S[i])), rev=(count.get(p)??0)+1;
   count.set(p,rev);
   const mod=p*BigInt(rev);
   if(mod>cap || all.has(mod))throw Error("literal modulus");
   all.add(mod);
 }
 if(all.size!==r)throw Error("report count");
}
```
The construction decides a prime-candidate predicate. It does not select which prime is next.
