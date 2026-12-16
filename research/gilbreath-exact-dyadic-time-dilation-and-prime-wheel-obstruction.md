# Exact dyadic time dilation of a Gilbreath first hit

Let D be adjacent absolute differences; let S_b repeat each entry b times. On a one-sided nonnegative real tape a, **D^b S_b a = S_b D a for every a if and only if b is a power of two.** The boundary version below holds over the integers, with no signs or modular reductions assumed in the interior.

For b=2, one step interleaves zeros and D a, and a second duplicates D a. Iterating this identity proves sufficiency. Necessity already follows from the two-letter binary tape (0,1). Its repeated tape has one transition; after b steps all remaining b entries must be ones, but they are the b coefficients of (1+X)^(b−1) over F₂. Factoring by the binary digits in characteristic two gives all b coefficients only when b−1 has no missing lower bit.

### Between samples, and at the wall

Write the gap row as (w,a), where w is the marked first gap; W_t is its wall at gap-row time t. Then W_(t+1)=|W_t−(D^t a)_0|. Dilate a only, not w. For t=qb+r with 1≤r<b, the tail consists of blocks indexed by j: block j has b−r initial zeros and the last r entries are (D^(q+1) a)_j times the mod-two Pascal row of order r−1. Indeed at the first step the nonzero entries occur at block ends and are b apart. Their cones are disjoint through the bth step, and a single 0/h pulse propagates exactly by XOR. In particular the dilated tail's first cell is zero except at sampled times qb, when it is (D^q a)_0.

Consequently the dilated wall is W_0 at time zero and repeats W_(q+1) exactly at times qb+1 through (q+1)b. A first unequal wall value at positive time F moves to (F−1)b+1. If two full gap arrays first become equal at positive time H, the dilated arrays first become equal at (H−1)b+1, not Hb: every intermediate Pascal block has a coefficient one, so equality anywhere in that block of times is equivalent to equality of the next undilated tail and wall. These statements preserve exact integer heights, not just parity.

### The sharp cap for postponing an erased first hit

Use the two infinite gap rows (1,2,2,4,4,…) and (1,2,6,4,4,…), with 4 constant in both tails. Their time-one tails are (0,2,0,…) and (4,2,0,…), and the common time-two tail is (2,2,0,…). Their walls are 1,1,1,1,… and 1,1,3,1,…, respectively; thereafter the even tails stay at heights at most two. For all dyadic b, the dilated second wall is 3 exactly at gap times b+1 through 2b and the full arrays coincide from 2b+1. The clean wall stays 1. The increasing label tapes, obtained by summing gaps from the same label, agree coordinatewise modulo 4 at every b. Their top gap cap stays 6 and all gaps after the marked 1 are positive and even.

The cap is sharp for an arbitrarily postponed first hit in this model. At cap 4 all positive even tail gaps are 2 or 4. After one step every even-tail cell is 0 or 2 forever, so if the odd wall is still 1 after its first step it can never leave 1.

### A splice with the same future labels and a fixed mod-8 shadow

Apply the same theorem to the [cap-14 two-gap splice](https://github.com/eliottcassidy2000/math/blob/f6e8c320112e2477afa6f31d78f70c235c3eea13/research/fermat-gilbreath-wheel-splice-first-hit-erasure.md). With prime-triangle depth counted from the original labels, the new wall is 5 on depths 7b+2 through 8b+1, then 3 on 8b+2 through 9b+1, and is 1 otherwise. The first whole-row equality is at depth 11b+2. Repeating the two changed gaps keeps their summed difference zero and every individual difference a multiple of 8, so the top labels still share an exact suffix and are congruent modulo 8 everywhere. All-coordinate parity in every row therefore still agrees.

### Where the prime argument breaks

An even gap g repeated b times creates b+1 labels in arithmetic progression. If these labels exceed b+1 and are prime, every odd prime ℓ≤b+1 divides g; otherwise the first ℓ labels cover all residues modulo ℓ. More generally, for wheel-unit labels at all odd primes through b+1 this divisibility is necessary without any threshold on the labels. Thus a cap C for such a block must satisfy C≥2∏_(3≤ℓ≤b+1)ℓ, over primes ℓ. This bound is exact for this **one finite wheel**: take the gap equal to the product including 2 and the start coprime to every wheel prime. It does not guarantee primality, let alone consecutiveness. In particular a cap 14 cannot maintain this wheel once b≥4. A prime proof would have to use information not preserved by literal dyadic replication.

### Replay

The following checks 4,702 whole rows on the two examples, including intermediate Pascal coordinates and exact first equality, and the two-letter necessity test for 1≤b≤128.
```js
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const S=(a,b)=>a.flatMap(v=>Array(b).fill(v));
const W=[..."3633366363375673563753336333663633753373573563336366636337537533636633375366366753373563663373536636337533735636663633373563753373356366333633373563376573563663336337335633753375373563336636636373536333563336333663736353373633356366333667336353373563675"].map(x=>2*Number(x));
let count=0;
function replay(row,b,edit){
 let a=[row[0],...S(row.slice(1),b)], z=[row[0],...S(edit.slice(1),b)], x=row,y=edit;
 let fail=[],heal=null;
 for(let t=0;t<a.length+row.length*b && a.length;t++){
   if(t>0&&(t-1)%b===0){x=D(x);y=D(y);}
   if(a[0]!==x[0]||z[0]!==y[0])throw Error("wall");
   if(z[0]!==1)fail.push(t);
   if(heal===null&&a.every((v,i)=>v===z[i]))heal=t;
   if(t%b===0){const wanted=t===0?row:x;
     if(S(wanted.slice(1),b).some((v,i)=>a[i+1]!==v))throw Error("sample");
   } else {
     const r=t%b;
     for(let i=0;i<a.length-1;i++){
       const j=Math.floor(i/b), k=i%b-(b-r);
       const v=k>=0&&(k&(r-1))===k?x[j+1]:0;
       if(a[i+1]!==v)throw Error("Pascal");
     }
   }
   count++;a=D(a);z=D(z);
 }
 return {fail,heal};
}
const H=[1,2,2,4,2,4,2,4], A=[...H,...W.slice(0,20)], B=A.slice();
B[8]=14;B[9]=4;
for(const b of [1,2,4,8,16,32,64]){
 const {fail,heal}=replay(A,b,B);
 if(fail.length!==2*b||fail[0]!==7*b+1||fail.at(-1)!==9*b||heal!==11*b+1)throw Error("splice");
}
for(let b=1;b<=128;b++){
 let a=S([0,1],b);
 for(let t=0;t<b;t++)a=D(a);
 if(a.every(x=>x===1)!==((b&(b-1))===0))throw Error("factor");
}

for(const b of [1,2,4,8,16,32]){
 const mk=v=>[1,...Array.from({length:20},(_,i)=>v[Math.min(i,3)])];
 const {fail,heal}=replay(mk([2,2,4,4]),b,mk([2,6,4,4]));
 if(fail.length!==b||fail[0]!==b+1||fail.at(-1)!==2*b||heal!==2*b+1)throw Error("cap6");
}
console.log(count);
```
