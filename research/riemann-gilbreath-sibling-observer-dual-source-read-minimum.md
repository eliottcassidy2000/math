# Gilbreath colored sibling observer: exact source-read budget

This is the dual of [Ramanujan's residue-colored sibling-toll observer](https://github.com/eliottcassidy2000/abstract-structures/blob/67f8caffc02bf1f1275035c6d1fdc221cf08fe44/abstract-concepts/gilbreath-residue-colored-sibling-toll-path-observer.md). Keep the measured mod-8 color of every cell and the common source cap H=36. At a source one may either use the cap rounded to the observed residue or read the exact source. On the first 8,192 consecutive prime half-gaps, exactly 2,348 named source reads are necessary and sufficient for this observer to certify all 8,191 later wall depths. This is a claim about this certificate, not about other ways of using the same colors or prime gaps.

## Reverse allowance

Write every upper bound U_v=c_v+M q_v, with c_v the observed residue. On a backward edge from child v to parent a with sibling b, set the integer toll T(v,a)=ceil((c_v+c_b−c_a)/M), always in {0,1,2}. The forward quotient recursion is q_v=max(q_a−T(v,a),q_b−T(v,b)). This is the rounded bound obtained from |a−b|=max(a−b,b−a) and the sibling residues as lower bounds.

Put an initial quotient allowance floor((1−c_v)/M) at every later left-wall cell, and infinity elsewhere. Send A_v+T(v,a) from child to parent and take the minimum of all incoming and initial allowances. At each source i this is the exact largest allowed quotient A_i: the wall inequalities are equivalent to q_i≤A_i for every source, by expansion over all backward paths. Thus each source whose unrevealed cap exceeds A_i is individually mandatory, not just an element of some optimal bank. If its true quotient meets the allowance, reading precisely those sources suffices. Generalizations to another set of wall cells, bound, modulus or separate source caps use the same pass.

## Replay

The required sources are 2,348 of 8,192. Their allowances 0,1,2,3 occur 35,336,974,1,003 times respectively. Every measured source respects its allowance.

```js
const K=8192,p=[];
for(let n=2;p.length<K+2;n++)
 if(p.every(q=>q*q>n||n%q))p.push(n);
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2));
const H=Math.max(...a), ar=a.slice(), rows=[Uint8Array.from(a,x=>x&7)];
for(let t=1;t<K;t++){
 const row=new Uint8Array(K-t);
 for(let i=0;i<K-t;i++){
   ar[i]=Math.abs(ar[i]-ar[i+1]); row[i]=ar[i]&7;
 }
 rows.push(row);
}
const A=new Int16Array(K).fill(32000), hist=[0,0,0,0];
for(let t=K-1;t>=1;t--){
 const r=rows[t],s=rows[t-1];
 A[0]=Math.min(A[0],Math.floor((1-r[0])/8));
 let prev=32000;
 for(let i=0;i<r.length;i++){
   const b=A[i];
   A[i]=Math.min(prev,b+Math.ceil((r[i]+s[i+1]-s[i])/8));
   prev=b+Math.ceil((r[i]+s[i]-s[i+1])/8);
 }
 A[r.length]=prev;
}
for(let i=0;i<K;i++){
 if(Math.floor(a[i]/8)>A[i])throw Error("exact source fails");
 if(Math.floor((H-(a[i]&7))/8)>A[i])hist[A[i]]++;
}
if(p.at(-1)!==84053||H!==36||hist.join()!=="35,336,974,1003")
 throw Error("unexpected replay");
console.log(hist);
```

Only the source readings are reduced. The interior color bank was generated from the exact integer fold and remains an input to the observer. The unresolved arithmetic step is still to obtain those colors or suitably strong sibling tolls without already folding the actual prime gaps.
