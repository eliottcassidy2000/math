# One excluded cleared flag can amplify clearance without bound on a different CRT chart

The [leading shift-30 row](https://github.com/eliottcassidy2000/math/blob/9b0b02cc717515f6c344a8f11053f934aa791c4d/research/littlewood-gilbreath-one-off-core-flag-two-site-all-tail-bound.md) requires two off-core positive flags to violate the same-mean binomial bound for a core pair. This is a property of that chart. In a deliberately imbalanced two-prime chart, one flag suffices and the amplification is unbounded. In fact the two-prime problem has a closed sharp bound.

Fix two independent primes with a and b eligible residues, a,b≥2, and one excluded site which can clear at **either** prime. Two retained sites never share an eligible residue at either prime. Condition on the excluded site clearing. Write d=a+b−1 and m=min(a,b). The ratio of actual pair clearance to the same-mean binomial clearance is at most

    4d/(m+1)^2.

The bound is attainable for all such eligible counts with nonempty protected sets in a designed CRT chart. Hence a single flag can break the bound iff 4(a+b−1)>(min(a,b)+1)^2, when maximizing over charts under these hypotheses.

## Two-rook proof

The conditioning event is the union of one row and one column in the a-by-b residue rectangle. It has exactly d equally weighted phase pairs. Because the retained sites use distinct choices at each prime, clearing both can occur on at most two phase pairs: the two placements of the two sites across the two primes. If none occur the gain is zero. If exactly one occurs, it lies on an exterior row or column that must clear one of the retained sites on every cell of that line. The sum of the two individual clearance counts on the conditioning event is at least m+1, yielding the displayed bound.

If both joint clearances occur, the two exterior choices must hit the **same** retained site (otherwise they cannot meet both oppositely placed phase pairs). That site is then always cleared on the conditioning event, and the other clears on exactly two cells. The ratio is 8d/(d+2)^2, no larger than the displayed bound because d+2≥2m+1≥√2(m+1). This covers every possible incidence. To attain equality in the single-pair case, the smaller exterior line should clear A throughout, with B protected at that line's prime and clearing in exactly one cell on the line. The other exterior line hits neither additional retained site. All these patterns are CRT-realizable: prescribe protected and legal residue classes separately and lift the named sites; add a common modulus to an endpoint if needed to put the marked sites in the interior. This preserves all protected classes.

## Explicit literal family

Take primes q>7 and 7 with protected half-offsets {0,1,2,3,4+7q}. The eligible counts are a=q−5 and b=2. Take excluded offset C=6, retained A=6+jq with j in 1,…,6 chosen so A≡0 mod 7, and retained B=iq with i in 1,…,6 chosen so B≡5 mod 7. These are distinct interior sites. At q, A and C share the legal class 6 and B is protected. At 7, A is protected and B,C occupy the distinct eligible classes 5 and 6. Before conditioning the two retained clearance flags are independent. After reading C cleared, the d=q−4 outcomes give A on two, B on one, and both on one. Thus

    P(both | C cleared) = 1/(q−4),
    matched binomial    = 9/[4(q−4)^2],
    amplification       = 4(q−4)/9.

For example at q=101 the exact ratio is 388/9, using a single unambiguous positive report. No negative reports are needed and no prime-tuple conjecture enters. The limiting amplification is a ratio of small probabilities, not a large absolute change. This designed chart differs from the leading cap-83 row and does not address prime occurrence or Gilbreath's conjecture.

```js
const mod=(x,q)=>(x%q+q)%q;
for(const q of [11,13,17,101,1009]){
 const E=[0,1,2,3,4+7*q],C=6;
 const A=C+q*[1,2,3,4,5,6].find(j=>mod(C+j*q,7)===0);
 const B=q*[1,2,3,4,5,6].find(j=>mod(j*q,7)===5);
 if(new Set([A,B,C]).size!==3||[A,B,C].some(x=>x<=0||x>=E.at(-1)||E.includes(x)))throw Error("interior marks");
 const legal=p=>Array.from({length:p},(_,i)=>i).filter(i=>!E.some(e=>mod(e,p)===i));
 let a=0,b=0,both=0,T=0;
 for(const u of legal(q))for(const v of legal(7)){
  const seen=x=>mod(x,q)===u||mod(x,7)===v;
  if(!seen(C))continue;T++;a+=+seen(A);b+=+seen(B);both+=+(seen(A)&&seen(B));
 }
 if(T!==q-4||a!==2||b!==1||both!==1)throw Error("exact phase count");
}
```

## Equal posterior marginals do not save the bound

In the explicit family change B to the literal half-offset 5, so it can now also clear at q. Both posterior marginals are 2/(q−4); the both-clear outcome is still unique. The two B-clear pairs are (6,5) and (5,6), whereas the A-clear pairs are (6,5) and (6,6), in the order (mod q, mod 7). Therefore the amplified ratio is now (q−4)/4, again unbounded, even though the comparator uses the true identical posterior marginals. At q=101 the amplification is 97/4.

This also attains the equal-marginal upper bound for m=2. In general, equal posterior marginals rule out the case of two joint outcomes: its marginals are 1 and 2/d, which are unequal for d≥3. In the one-joint case one line contributes at least m cells to one marginal, hence both marginals are at least m/d and the ratio is at most d/m².
