# Cyclic carries turn exponential monotone radix cost into a linear word code

On the literal moduli Q_n=A^n-B^n with A=2^180, B=3^86, [uniform monotone alphabets require exponential radix](https://github.com/eliottcassidy2000/math/commit/ef6ada0c51140fc1daf25b7d20b4d5dc396ea4ac). But *one coupled forbidden box* gives an explicit exact one-exception code in only (A-1)n binary blocks (A-1 full tours). Its constant is huge, but independent of n. The modulus is fully reachable for all sufficiently large prime n, and the exact subgroup order is n.

## Code

Keep one canonical binary word for each digit vector: at position j take the long choice in the first d_j tours, for 0<=d_j<A. Write u=A/B modulo Q_n. The normalized endpoint is x=sum_j d_j u^j. Delete the whole box [A-B,A-1]^n, except keep the one corner (A-B,...,A-B). Every residue then occurs once, with one extra at the all-short endpoint. This is not a full independent digit alphabet, so it avoids the exponential lower bound.

## Proof and constructive decoder

The relation A u^j=B u^(j+1) holds even at the last-to-first seam. Start from any nonnegative representative x in the first digit. Whenever d_j>=A, replace A units at j by B units at j+1; this strictly reduces the sum of the digits and keeps the residue. Larger batches of that carry are allowed. Upon stabilization all digits are in [0,A-1]. If every digit lies at least A-B, subtract A-B from every digit: this is an allowed relation, the sum of all cyclic carries, and the digits remain stable. Repeat if necessary. The resulting vector lies outside the forbidden box. Hence the A^n-B^n surviving vectors map onto Q_n residues and give a bijection. The reinserted corner represents zero by the same cyclic relation.

For all sufficiently large n, A-1 full tours are also optimal for any code required to use complete tours and having nonzero background. With T tours, at most (T+1)^n different multiplicity vectors are available, regardless of the choice of physical representatives. If T<=A-2, this is at most (A-1)^n < Q_n-1 for sufficiently large n, so even a negative one-exception law cannot hold. This does not rule out a different clock scheme that changes the block family. The finite construction implies no integer descent claim.

~~~js
for(let A=3;A<=7;A++)for(let B=1;B<A;B++){
 const gcd=(x,y)=>y?gcd(y,x%y):x;if(gcd(A,B)!==1)continue;
 for(let n=2;n<=5;n++){
  const q=A**n-B**n;let J=1;while(B*J%q!==1)J++;
  const u=A*J%q,w=[1];for(let j=1;j<n;j++)w.push(w[j-1]*u%q);
  const bins=Array(q).fill(0);
  for(let k=0;k<A**n;k++){
   let h=k,sum=0,low=false,corner=true;
   for(let j=0;j<n;j++){
    const z=h%A;h=(h-z)/A;sum+=z*w[j];
    if(z<A-B)low=true;
    if(z!==A-B)corner=false;
   }
   if(low||corner)bins[sum%q]++;
  }
  if(bins.some((x,i)=>x!==(i===0?2:1)))throw Error("carry code");
 }
}
~~~
