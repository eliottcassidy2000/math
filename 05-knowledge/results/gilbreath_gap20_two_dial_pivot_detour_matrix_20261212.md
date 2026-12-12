# The two-dial detour matrix is a temporary-site ledger

Use [Kaczynski's attained pivot-leg formula](https://github.com/eliottcassidy2000/math/commit/0f328c10c276f404ce24da3a6fa1ca41419e74d8) and the [whole-address geodesic census](gilbreath_gap20_all_peak_geodesic_crt_transport_cost_20261212.md). For a 5-side peak omission set A and a 26-side set B, denote the two masks of the unique width-two crossing by X=C∪{s}, Y=C∪{t}, with s in A and t in B (s=39,t=18 in half-offsets). Here C has nine sites. The exact extra number of physical actions needed to forbid triples is

    |C minus (A union B)| + |(A intersection B) minus C|.

These are exactly two kinds of temporary storage: omit a site both endpoints keep, or restore a site both endpoints omit. No weights, path counts, or depth-dependent choices appear in the formula.

## Algebra of the pivot

The attained width-two distance is |X minus A|+1+|Y minus B|, or 19−|C intersect A|−|C intersect B|. The unrestricted geodesic distance is d+2=10−|A intersect B|. Subtract and apply inclusion–exclusion to get the formula. Because both optima have the same total-dial surcharge of two, it also measures the extra minimum total dial changes.

## Which peaks pay which provisional site

The nine common pivot omissions in half-offsets are {140,222,288,414,422,527,567,588,617}. The first term is 1 exactly when the smaller-side peak does not omit 422, and when nonzero the temporary omission is always 422. This leaves one peak on the 5-side that pays no penalty to any of the 26.

Each of the four remaining smaller-side peaks has one optional omission from {74,252,402,539}, and pays another action exactly when the opposite peak shares it. On the 26-side, each of the four optional omissions occurs in exactly six peaks, these groups are disjoint, and the remaining two peaks carry none. So each nonzero row of the penalty matrix has six 2s and twenty 1s. This explains the counts 26,80,24, rather than merely recovering them by routing.

Drop the zero row and denote the resulting 4×26 matrix by P. Its columns are six copies of each of the four vectors 1+e_i, and two copies of 1. In particular:

    P P^T = 6 I + 38 J.

The nonzero squared singular values are 158,6,6,6. All four nonzero integral Smith factors are 1, since subtracting a column 1 from 1+e_i gives e_i. The coarse transport loss therefore has a four-dimensional primitive integral register even though its real Gram is not unimodular. The calculation uses the exact marked wheel, not actual prime occurrence.

## Replay of the endpoint ledger

The code regenerates all 31 peak masks and the 5/26 split and computes the loss formula directly. It needs no enumeration of whole-address routes beyond the cited pivot theorem.

```js
console.log((()=>{
const core=[0,5,12,14,23,24,33,35,44,45,54,63,72,80,87,92,99,105,110,117,120,122,129,138,143,149,158,165,168,170,177,182,183,189,198,203,204,210,219,224,227,233,234,239,248,254,255,260,269,278,285,294,302,309,318,327,333,338,347,348,354,357,362,369,375,380,387,390,392,399,408,413,423,428,437,444,450,455,462,465,467,474,483,492,500,509,518,525,533,549,554,569,578,585,593,600,605,612,618,623,630,633,639,644,653,660,662,663,668,675,683,690,695,698,704,707,714,717,725,728,737];
const left=[263,275],right=[[540,560],[540,564],[542,560]];
const ps=[];for(let q=2;q<=3000;q++)if(ps.every(p=>q%p))ps.push(q);
const sort=a=>a.sort((x,y)=>x-y);
const sites=(x,y)=>sort([...core,x,...y]);
const word=s=>s.slice(1).map((v,i)=>String.fromCharCode(48+v-s[i])).join("");
const rp=w=>[...w].reverse().join("");
const diff=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function literal(w,j=w.length-1){let a=[...w].map(c=>c.charCodeAt(0)-48);while(j--)a=diff(a);return a;}
function holes(s,q){return q-new Set(s.map(x=>x%q)).size;}
const admissible=s=>ps.every(q=>q===2||q>s.length||holes(s,q)>0);
const S=left.flatMap(x=>right.map(y=>sites(x,y))),A=S.map(word),W=A.concat(A.map(rp));

const U0=Array.from({length:738},(_,i)=>i);
const holeset=(set,p)=>{const a=new Set(set.map(x=>x%p));return Array.from({length:p},(_,j)=>j).filter(r=>!a.has(r));};
const forced=ps.filter(p=>p>2&&holeset(S[0],p).length===1);
const U=U0.filter(x=>forced.every(p=>x%p!==holeset(S[0],p)[0]));
const R=ps.filter(p=>p>2&&p<=U.length&&holeset(U,p).length===0);

const M=S.map(s=>new Set(s));
const ids=U.map((_,i)=>1n<<BigInt(i)), packed=S.map(s=>{
 const a=new Set(s);return U.reduce((x,u,i)=>a.has(u)?x|ids[i]:x,0n);
});
const pop=b=>{let n=0;for(;b;b&=b-1n)n++;return n;};
const WW=R.map(p=>Array.from({length:p},(_,j)=>U.reduce((m,i,k)=>i%p===j?m|ids[k]:m,0n)));
function omissions(k){
 const B=new Set();
 function go(i,m){
  if(pop(m)>k||packed.every(s=>(s&m)!==0n))return;
  if(i===WW.length){B.add(m);return;}
  for(const a of WW[i])if(packed.some(s=>(s&(m|a))===0n))go(i+1,m|a);
 }
 go(0,0n);
 return B;
}
function full(k){
 const D=omissions(k), E=new Set();
 const keep=m=>packed.some(s=>(s&m)===0n);
 function ext(i,m,n){
  if(n===0){E.add(m);return;}
  for(;i<U.length;i++)if(!(m&ids[i])&&keep(m|ids[i]))ext(i+1,m|ids[i],n-1);
 }
 for(const d of D)ext(0,d,k-pop(d));
 return E;
}

const p32=Array.from({length:7},(_,j)=>U.map((_,i)=>i>>5===j?1<<(i&31):0));
const a=new Int32Array(208);
function entry(m){
 let n=0,prev=-1,H=0;
 for(let j=0,q=m;j<7;j++,q>>=32n){
  const b=Number(q&4294967295n);
  for(let i=32*j;i<Math.min(U.length,32*(j+1));i++)if(!(b&p32[j][i])){
   if(prev>=0){a[n++]=U[i]-prev;H|=a[n-1];}prev=U[i];
  }
 }
 for(let d=0;;d++){
  if(H<2)return d;
  H=0;n--;
  for(let i=0;i<n;i++){const x=a[i]-a[i+1];a[i]=(x^(x>>31))-(x>>31);H|=a[i];}
 }
}

const primes=ps.filter(p=>p>2&&p<=89);

let states=[[0n,0,63]];
const cut=p=>Array.from({length:p},(_,j)=>U.reduce((m,x,i)=>x%p===j?m|ids[i]:m,0n)).filter(m=>packed.some(s=>!(s&m)));
for(const p of primes){
 const C=[...new Set(cut(p))];if(C.length===1&&C[0]===0n)continue;
 const next=new Map();
 for(const [m] of states)for(const a of C){const v=m|a;if(pop(v)>8||packed.some(s=>s&v))continue;const s=v.toString(36);if(!next.has(s))next.set(s,[v]);}
 states=[...next.values()];
}
const peaks=states.map(([m])=>m);
const group=peaks.map((_,i)=>i);
const write=(a,b)=>{const s=group[a],t=group[b];for(let i=0;i<group.length;i++)if(group[i]===t)group[i]=s;};
for(let i=0;i<peaks.length;i++)for(let j=0;j<i;j++)if(pop(peaks[i]^peaks[j])===2)write(i,j);
const off=m=>U.filter((x,i)=>!!(m&ids[i]));

const C=U.reduce((m,x,i)=>[140,222,288,414,422,527,567,588,617].includes(x)?m|ids[i]:m,0n),z=ids[U.indexOf(422)];
const E=peaks.filter(m=>m&ids[U.indexOf(39)]), F=peaks.filter(m=>m&ids[U.indexOf(18)]);
if(E.length!==5||F.length!==26)throw Error("peaks");
const P=E.map(a=>F.map(b=>{
 const c=C&~(a|b),d=(a&b)&~C;
 if(c!==((a&z)?0n:z)||d&&(!c||pop(d)!==1||![74,252,402,539].includes(off(d)[0])))throw Error("required temporary move");
 return pop(c)+pop(d);
})).filter(r=>r.some(Boolean));
const Gram=P.map(r=>P.map(s=>r.reduce((n,v,i)=>n+v*s[i],0)));
if(P.length!==4||Gram.some((r,i)=>r.some((v,j)=>v!==(i===j?44:38))))throw Error("Gram");
return {Gram,rows:P,small: E.map(off),large:F.map(off)};
})());
```
