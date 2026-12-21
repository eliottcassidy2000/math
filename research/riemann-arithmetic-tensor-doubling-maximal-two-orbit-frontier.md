# Doubling uniquely maximizes the two-orbit leakage frontier, up to swapping shores

In the [mass-two prime clock](https://github.com/eliottcassidy2000/math/blob/1e1a01137d28a0f2b6b9d4bbae046dfbec69f958/research/riemann-arithmetic-tensor-two-orbit-leakage-linear-frontier.md), normalize the omitted square mark to absolute index 1 by scaling the pair distance. Let the other mark have absolute ratio a, with 1<=a<=h=(p−1)/2, for p=3 mod 4, p>=7. There is one sign of a in the desired nonsquare orbit. The maximum number of nondominated choices is **(p+1)/4**, attained only at a=2 or a=h (the absolute inverse of two), which exchange the roles of the two budgets.

To prove the maximum, write q(d)=|ad|_p. Costs decrease as either d or q increases. Scanning d downward from h, the frontier consists of the new records of q, ending at the unique record q=h. For a=1 there is just one. For a=2 the explicit count is (h+1)/2, and swapping the coordinates gives the same count at a=h.

Now exclude those three ratios. Between successive records let u be the decrease in d and v the increase in q. Both are positive integers. If the signed residues have the same sign, au=±v mod p, so no step with (u,v) in {(1,1),(1,2),(2,1)} occurs: it would give an excluded ratio. If the signs are opposite, au=±(2q+v) mod p, where q is the earlier record. For any fixed (u,v) from that list there is at most one eligible q: the two possible residues for 2q+v in [1,p−1] are complementary and have opposite parity, while the sum has fixed parity v mod 2. Thus across the entire record chain the three short steps can save at most 2+1+1=4 from the baseline length four per step.

Let b=q(h), and let c be the distance where q(c)=h. For a chain with s records, the total length measured by u+v is exactly 2h−b−c. Therefore
```
4(s−1) <= 2h−b−c+4.
```
Here b,c>=2 since a=2 and its absolute inverse are excluded. Because h is odd, this already gives s<=(h+1)/2. Equality needs b+c<=6. But 2b=±a and 2c=±a^(-1) modulo p, so 4bc=±1 modulo p. The unordered possibilities (2,2),(2,3),(2,4),(3,3) leave only p in {7,11,23,31} in the stated prime class. The finite scan below rules out any extra tie in those cases.

```js
for (const p of [7,11,23,31]) {
  const h=(p-1)/2, best=(h+1)/2;
  const count=a=>{
    let hi=0,n=0;
    for (let d=h;d;d--) {
      const t=(a*d)%p,q=Math.min(t,p-t);
      if(q>hi){hi=q;n++;}
    }
    return n;
  };
  const ties=Array.from({length:h},(_,i)=>i+1).filter(a=>count(a)>=best);
  if(ties.join(",")!==[2,h].join(","))throw Error("tie at "+p);
}
```

This identifies doubling as an extremal placement of omitted marks, not just a convenient example. The two registers' costs themselves are formal marked comparison constraints, not estimates for prime-gap data.
