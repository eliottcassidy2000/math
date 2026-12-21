# The optimal one-lie banks for the 25-rank Gilbreath window form a product after one repair

**Exact finite classification.** In the cutoff-2909 wheel window, recognize the actual ordered 25-rank tape against every legal rival. A fixed physical read is one unindexed site-membership bit or one named digit at an indexed rank. One adversarial wrong answer is allowed. This extends [the exact 27-read optimum](https://github.com/eliottcassidy2000/abstract-structures/blob/afe5d86977ffe78aade0ea5df0afa88579b58ab3/abstract-concepts/gilbreath-full-block-one-lie-optimal-27-mixed-reads.md) by classifying **all 3,240,000 optimal banks**. No conclusion here is a uniform bound on prime gaps or on the Gilbreath leading column.

## The one exception to the tensor product

The 29 single swaps give five disjoint read inventories. Their exact minimum sizes are 10, 3, 8, 3, 3, and the numbers of minimizers are 27, 20, 90, 20, 4. Any full optimal bank picks one from each: no read outside the five inventories can help attain their lower bounds.

For a rival, project its disagreement mask onto these inventories. The minimum distance over the product is literally the sum of the five local minima. Of 41,031 rivals, just **two** have distance below three for any bank in this product. They have the **same projected mask**, lying wholly in the third inventory. In one rival the actual ranks 968191–968195 are replaced by 14957801, 14957809, 14957821, 14957827, 14957849; the other also replaces rank 968196 by 14957893. Their common projected disagreements are 14957801, 968191:3, 968191:4, 968192:2, 968192:3, 968193:2, 968193:5, 968193:6, 968193:7, 968193:8. Among the 90 third-inventory banks, 15 score two, 45 score three and 30 score four. Only the first 15 are excluded, with no other restriction and no coupling left between inventories.

The distribution by number of unindexed site bits is the product
```
(24z^4+3z^5)(4+12z+4z^2)(10z^2+30z^3+25z^4+10z^5)(4+12z+4z^2)(1+3z).
```
Thus every site count from **6 to 15** occurs with total 27, equivalently **12 to 21** indexed digits. This does not change the unrestricted nine-digit lower optimum when total size is allowed to be larger. Eight reads are common to all optimal banks: 14957573, 14957581, 14957737, 14957741, 968184:3, 968188:3, 968189:2, 14957837. Here is a bank with the fewest site facts (numbers without a colon are site facts):
```
14957573 14957581 14957737 14957741 14957801 14957837 968184:2 968184:3 968185:2 968185:3 968188:3 968189:2 968190:2 968190:4 968190:5 968191:3 968191:4 968192:4 968192:5 968193:2 968193:4 968197:2 968197:3 968197:6 968208:2 968208:3 968208:4
```

## Archive links

- [Lucas carry tensor](https://github.com/eliottcassidy2000/math/blob/80ded4d2d31ea96c8d7f9d1deded57d5d48e9c64/research/weil-odd-prime-gilbreath-two-apex-lucas-carry-tensor.md): independent digit coordinates give a product, but named signed carries can add a coupled term. Here the potentially coupled rival repairs one factor only; the product survives after pruning.
- [Gilbreath mixed repair](https://github.com/eliottcassidy2000/abstract-structures/blob/9ca6de7b37e9d6498ec39cd04e1375846b1b26c8/abstract-concepts/gilbreath-one-lie-with-indexed-digit-repair.md): minimizing one read type and minimizing total physical reads give genuinely different frontiers (nine indexed bits are not enough for a 27-read bank).
- [1440 reflection equals torus](https://github.com/eliottcassidy2000/math/blob/80ded4d2d31ea96c8d7f9d1deded57d5d48e9c64/01-canon/theorems/THM-1440-reflection-equals-torus.md): 1440 also occurs here, as the number of 15-site optimal banks, by taking the leading term of every factor. This is a numerical echo, not a common mechanism.

## Exact replay

These are the already forced local rank menus. To verify against the original endpoint and wheel setup as well, use the cited 27-read note's independently listed aggregate survivor set and ordered residue tape. The per-component search branches on an unfilled disagreement requirement, choosing exactly the outstanding deficit from its unused reads. Every feasible extension has one such subchoice, so no minimum bank is missed. The replay checks the projected lower distances without enumerating each product bank against each tape.

```js
const A={"a":968183,"actual":[14957519,14957573,14957633,14957653,14957681,14957729,14957737,14957771,14957809,14957821,14957849,14957863,14957893,14957897,14957947,14958017,14958019,14958029,14958037,14958043,14958049,14958059,14958061,14958103,14958107,14958127,14958133],"V":[[14957519],[14957561,14957573,14957581,14957633],[14957573,14957581,14957633,14957653],[14957581,14957633,14957653,14957681],[14957633,14957653,14957681,14957729],[14957653,14957681,14957729,14957737],[14957681,14957729,14957737,14957741],[14957699,14957759,14957771],[14957729,14957737,14957741,14957801,14957809,14957821],[14957737,14957741,14957801,14957809,14957821,14957837],[14957741,14957801,14957809,14957821,14957837,14957849],[14957759,14957771,14957827,14957863],[14957801,14957809,14957821,14957837,14957849,14957893],[14957809,14957821,14957837,14957849,14957893,14957897],[14957827,14957863,14957947,14958007],[14957837,14957849,14957893,14957897,14958017],[14957863,14957947,14958007,14958019],[14957893,14957897,14958017,14958029],[14957897,14958017,14958029,14958037],[14957947,14958007,14958019,14958043],[14958017,14958029,14958037,14958049],[14958019,14958043,14958059],[14958029,14958037,14958049,14958061],[14958043,14958059,14958103,14958107],[14958059,14958103,14958107,14958127],[14958103,14958107,14958127,14958131],[14958133]]};
const o=(A=>{
 const T=A.actual.slice(1,-1),V=A.V.slice(1,-1), N=[...new Set(V.flat())].sort((x,y)=>x-y), U=N.filter(x=>!T.includes(x));
 const sm=new Map(N.map((x,i)=>[x,1n<<BigInt(i)])), lm=N.map(String);
 const dm=V.map((v,i)=>Array.from({length:24},(_,d)=>v.some(x=>((x^T[i])>>d)&1)?(lm.push((A.a+1+i)+":"+d),1n<<BigInt(lm.length-1)):0n));
 function delta(i,x){let z=x^T[i],m=sm.get(x)^sm.get(T[i]);while(z){const b=z&-z;z^=b;m|=dm[i][31-Math.clz32(b)]}return m;}
 function dif(w){let s=0n,d=0n;for(let i=0;i<T.length;i++){const m=delta(i,w[i]);s^=m&site;d|=m&~site;}return s|d;}
 const site=(1n<<BigInt(N.length))-1n;
 let sets=[];
 for(const x of T)for(const y of U){const w=T.filter(v=>v!==x).concat(y).sort((a,b)=>a-b);if(w.every((v,i)=>((v^T[i])&3)===0))sets.push(dif(w));}
 let C=[];
 for(const m of sets){let q=m;C=C.filter(c=>{if(c&q){q|=c;return false;}return true;});C.push(q);}
 const pc=m=>{let n=0; for(;m;m&=m-1n)n++;return n;};
 const label=m=>lm.filter((_,i)=>m&(1n<<BigInt(i)));
 function goComp(c,k=3){let cc=sets.filter(m=>m&c),best=pc(c),ans=new Set(),seen=new Set();
 function visit(t,z){if(z>best||seen.has(t))return;seen.add(t);let w=0n,need=0,min=Infinity;for(const s of cc){const r=k-pc(s&t);if(r<=0)continue;const u=s&~t,n=pc(u);if(z+r>best||n<r)return;let b=1;for(let i=0;i<r;i++)b=b*(n-i)/(i+1);if(b<min){w=u;need=r;min=b;}}
 if(!w){if(z<best){ans.clear();best=z;}ans.add(t);return;}
 function choose(u,q,d){if(!d){visit(q,z+need);return;}while(u){const b=u&-u;u^=b;choose(u,q|b,d-1);}}
 choose(w,t,need);
 }
 visit(0n,0);return {best,ans:[...ans]};}
 function words(i,last,pre,Y){if(i===T.length){if(pre)Y(pre);return;}for(const x of V[i])if(x>last){words(i+1,x,pre||x!==T[i],Y);}}
 return {T,V,N,sets,C,pc,label,dif,site,goComp,lm};
})(A);
const Z=o.C.map(c=>o.goComp(c)), all=o.C.reduce((x,y)=>x|y,0n);
let n=0,w=[],needs=new Map();
const cache=o.C.map(()=>new Map());
function go(i,last){
 if(i===o.T.length){
  if(w.every((x,j)=>x===o.T[j]))return;
  n++; const m=o.dif(w)&all;let lower=0;
  for(let k=0;k<o.C.length&&lower<3;k++){
   const q=m&o.C[k], c=cache[k];
   if(!c.has(q))c.set(q,Math.min(...Z[k].ans.map(b=>o.pc(b&q))));
   lower+=c.get(q);
  }
  if(lower<3)needs.set(m,(needs.get(m)||0)+1);
  return;
 }
 for(const x of o.V[i])if(x>last){w[i]=x;go(i+1,x);}
}
go(0,0);
if(n!==41031||needs.size!==1||[...needs.values()][0]!==2)throw Error("rivals");
const m=[...needs.keys()][0];
if(o.C.filter(c=>!!(c&m)).length!==1)throw Error("factorization");
let F=[1],sizes=[];
for(const [i,z] of Z.entries()){
 const H=Array(28).fill(0);let s=0;
 for(const b of z.ans)if(!(m&o.C[i])||o.pc(m&b)>=3){H[o.pc(b&o.site)]++;s++;}
 sizes.push([z.best,z.ans.length,s]);
 const G=Array(28).fill(0);
 for(let i=0;i<F.length;i++)for(let j=0;j+i<28;j++)G[i+j]+=F[i]*H[j];
 F=G;
}
if(String(F)!=="0,0,0,0,0,0,3840,46560,230400,602160,906960,820560,456240,147600,24240,1440,0,0,0,0,0,0,0,0,0,0,0,0")throw Error("polynomial");
console.log({n, sizes, dangerous:o.label(m), F, total:F.reduce((a,b)=>a+b)});

```
