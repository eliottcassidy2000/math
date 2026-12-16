# Exact mixed-fault feedback budgets without the trusted mark count

The object is the 64 named Gilbreath wheel motifs. Ask the number of occupied residues at a distinct prime greater than five. A wrong report can be any integer; a located erasure is explicitly indicated, consumes its prime, and does not constrain the motif. The count of marks is **not** supplied.

| Wrong reports | Located erasures | Exact adaptive reads (minimum prime cap at that depth) | Exact fixed reads (minimum prime cap) |
|---:|---:|---:|---:|
| 0 | 1 | **4 (31)** | 5 (53) |
| 0 | 2 | **5 (43)** | 8 (47) |
| 1 | 1 | **7 (47)** | 9 (89) |
| 2 | 0 | **8 (71)** | 12 (71) |

The fixed answers are the distance 2, 3, 4 and 5 rows of the [untrusted-count fixed-bank calculation](https://github.com/eliottcassidy2000/math/blob/a61167ff525b92e2a21e1dbb29e38dbc002fe974/research/gilbreath-motif-read-budgets-without-trusted-count.md). With the count trusted, the [mixed-fault study](https://github.com/eliottcassidy2000/math/blob/52be209aaea4d8b1d2ec9b0ac34293d0fb01b95a/research/heraclitus_gilbreath_sixty_four_motif_mixed_fault_feedback_20261216.md) instead needs 3, 4, 6 and 8 adaptive reads. Forgetting the count costs a read in each of the three cases with erasures, but none for two wrong reports. The former minimum of eight with count known also supplies the global lower bound for that last row.

## Minimax proof

Use one mask per number of wrong reports spent, and a separate erasure budget. For each query try all ordinary answer classes and the outside-alphabet class; for an erasure leave the masks unchanged. A pair with remaining wrong budgets (a,b) and erasure budget (r) is still jointly defensible whenever at most (a+b+r) distinguishing queries remain, including the depth limit. Each genuine disagreement can spend one of the two wrong budgets or a common erasure. If the remaining depth is exactly the required number of distinctions for a pair, a nondistinguishing next query cannot suffice, since it could get the true shared answer. The replay uses only a weaker union of these forced menus, which is safe for exclusion.

Larger primes than 206 only measure the count. We include thirteen distinct realizations of that partition through 277, more than the maximum depths, before excluding a shorter strategy on the whole inventory. This matters precisely when the count is not known: unlike the trusted-count case it is not safe to discard those reads as constant. Each recursive success constructs a policy by retaining the winning query at every state; each failure exhausts admissible next queries. Claims are about the motif codebook, not prime occurrence.

Related mechanisms: [untrusted antipodal prefix](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-clock-untrusted-shallow-ledger.md) charges mismatch budgets to named pairs; [the unique-bank erasure toll](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/unique-cheapest-bank-forces-adaptive-erasure-overhead.md) separates losing a physical query from receiving an untrusted value; [the Frobenius grid target cross](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/named-frobenius-grid-cross-and-fault-price.md) is the complementary problem of recovering one named read instead of the full motif.

```js

const E=[[0,3,8,18,29,32,53],[0,6,14,27,41,47,71]],D=[[60,63],[72,75]],ph=[0,3],P=[];
for(let q=2;q<=277;q++)if(P.every(p=>q%p))P.push(q);
const mod=(a,p)=>(a%p+p)%p;
const clash=([a,h],[b,k])=>k-h<D[a][b];
const shape=X=>[...new Set(X.flatMap(([a,h])=>E[a].map(i=>i+h)))].sort((a,b)=>a-b);
const adm=S=>P.filter(p=>p>5&&p<=S.length).every(q=>new Set(S.map(x=>x%q)).size<q);
function extend(R){
 let T=[];for(const [X,S] of R){
   const hmax=Math.max(...X.map(([a,h])=>h+Math.max(...D[a])));
   for(let a=0;a<2;a++)for(let h=X.at(-1)[1]+1;h<hmax;h++)
    if(!mod(h-ph[a]+ph[X[0][0]],15)&&X.some(z=>clash(z,[a,h]))){
     const Y=[...X,[a,h]],U=shape(Y);if(adm(U))T.push([Y,U]);
    }
 }return T;
}
let R=[[[[0,0]],E[0]],[[[1,0]],E[1]]],C=[R];while(R.length&&C.length<12){R=extend(R);C.push(R);}

const X=C.slice(0,5).flat(),w=Math.max(...X.map(([,S])=>S.at(-1)));
const J=P.filter(p=>p>5&&p<=277),A=X.map(([,S])=>[S.length,...J.map(p=>new Set(S.map(h=>h%p)).size)]);

const count=x=>{let c=0;for(;x;x&=x-1n)c++;return c;};
function adapt(cap,D, trusted=-1, e=2, e0=0){
const H=[], primes=[], Sig=[], a=[];
J.forEach((p,k)=>{if(p>cap)return;const C=new Map();const val=A.map(r=>r[k+1]);val.forEach((r,i)=>C.set(r,(C.get(r)??0n)|(1n<<BigInt(i))));primes.push(p);H.push([...C.values()]);a.push(val);});
const F=(1n<<BigInt(H.length))-1n,ALL=(1n<<BigInt(A.length))-1n;
const L=H.map((_,i)=>1n<<BigInt(i));
const ids=A.map((_,i)=>1n<<BigInt(i)), I=new Map(ids.map((v,i)=>[v,i]));
const dif=A.map((_,i)=>A.map((_,j)=>a.reduce((s,c,k)=>s|(c[i]!==c[j]?L[k]:0n),0n)));
const bad=new Set;let states=0,hit=0;
function go(U,V,W,R,d,er){
 let T=U|V|W;if(!(T&(T-1n)))return 1;
 if(!d)return 0;

 const key=[U,V,W,R,d,er].join();if(bad.has(key)){hit++;return 0;}
 states++;
 let pairs=[],S=T;
 while(S){const b=S&-S;S^=b;const i=I.get(b),q=(U&b)?e:(V&b)?e-1:e-2;pairs.push([i,q]);}
 let must=0n;
 for(let i=1;i<pairs.length;i++)for(let j=0;j<i;j++){
  const [x,p]=pairs[i], [y,q]=pairs[j],need=p+q+1+er,D=dif[x][y]&R;
  let n=count(D);if(Math.min(n,d)<need){bad.add(key);return 0;}
  if(n===need&&d===need)must|=D;
 }
 let opts=[];
 for(let k=0;k<H.length;k++)if(R&L[k]&&(!must||must&L[k])){
  let m=new Set(),next=[],max=0;
  for(const b of [...H[k],0n]){const z=b&T;if(m.has(z))continue;m.add(z);
   let X=U&b,Y=e?((V&b)|(U&~b)):0n,Z=e>1?((W&b)|(V&~b)):0n;
   if(X===U&&Y===V&&Z===W){next=null;break}
   if(((X|Y|Z)&((X|Y|Z)-1n))===0n)continue;
   const s=count(X)*(d*d+d+2)+count(Y)*(2*d+1)+count(Z);
   next.push([X,Y,Z,s]);max=Math.max(max,s);
  }
  if(next)opts.push([max,k,next]);
 }
 opts.sort((a,b)=>a[0]-b[0]);
 for(const [_,k,N] of opts){
  N.sort((a,b)=>b[3]-a[3]);let ok=true;for(const [X,Y,Z] of N)if(!go(X,Y,Z,R^L[k],d-1,er)){ok=false;break;}
  if(ok&&(!er||go(U,V,W,R^L[k],d-1,er-1))){if(d===D)hit=primes[k];return 1;}
 }
 bad.add(key);return 0;
}
const T=trusted<0?ALL:A.reduce((w,row,i)=>row[0]===trusted?w|ids[i]:w,0n);
return {cap,D,trusted,result:go(T,0n,0n,F,D,e0),states,bad:bad.size,hit};
}

const cases=[
 [0,1,4,31,29,277],
 [0,2,5,43,41,277],
 [1,1,7,47,43,277],
 [2,0,8,71,67,null]
];
if(A.length!==64||w!==206)throw Error("codebook");
for(const [e,r,d,p,q,global] of cases){
 if(global&&adapt(global,d-1,-1,e,r).result)throw Error("depth");
 if(adapt(q,d,-1,e,r).result||!adapt(p,d,-1,e,r).result)throw Error("cap");
}

```
