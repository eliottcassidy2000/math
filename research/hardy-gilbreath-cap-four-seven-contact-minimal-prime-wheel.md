# The cap-four seven-contact exclusion needs exactly 3, 5, and 7

The [cap-four census](https://github.com/eliottcassidy2000/math/blob/32265c1f07698d9aec26bc3e3d7dc81caa1b33e8/research/gilbreath-cap-four-prime-right-edge-five-contacts.md) allows consecutive-prime gaps 2,4,6,8. It counts jointly optimal first-hit banks of positive right-edge drivers followed by twelve unit drivers, for seven zero contacts per launch. Its all-prime-modulus test excludes all candidates. The exact same exclusion requires only the three primes 3,5,7, and each is individually indispensable within the plain offset-residue sieve.

Using only these three primes in the unchanged suffix recurrence gives candidate counts 16,20,16,13,9,4,0 for contact counts 1,…,7. The set of three primes strictly suffices for exclusion, but it does not recover the three six-contact families (there are four six-contact survivors on this smaller wheel).

Dropping a modulus from the **full** cap-four wheel leaves the following seven-contact words surviving the other prime tests. Half-gaps are written from earliest to latest; the initial optimal bank is read at the right edge and followed by twelve ones.

```text
drop 3:   half-gaps 2242224424221     bank 1
drop 5:   half-gaps 234323432343213   bank 321
drop 7:   half-gaps 343234321212342   bank 221
```

For each word, partial sums doubled fill all residues at the dropped prime alone. Larger primes than the number of offsets are automatic; modulo 2 all offsets are even. Thus the obstruction cannot be certified by omitting any of 3,5,7 and merely adding other prime-modulus tests. For actual prime starts greater than 7 every one of these moduli is compulsory. The exceptional starts 5 and 7 are covered by the original proof's direct checks. One can ignore start 3 here, as the original cap-four claim assumes starts above 3.

For an independent check on the positive side, trial division of every integer in [391498504343,391498504399] reproduces the five-contact witness and the exact half-gap word 43212343213. The seven-contact obstruction says nothing about whether six occurs.

### Replay

Use the pinned suffix census with its residue list replaced by [3,5,7]. To verify necessity, each witness above can be checked independently:
```js
const rows=[["2242224424221","1",3],["234323432343213","321",5],
            ["343234321212342","221",7]];
for(const [w,b,p] of rows){
 let a=[...w].map(Number), edge="", offsets=[0];
 for(const d of a)offsets.push(offsets.at(-1)+2*d);
 while(a.length){edge+=a.at(-1);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
 const blocked=[2,3,5,7,11,13,17].filter(q=>new Set(offsets.map(x=>x%q)).size===q);
 if(edge!==b+"1".repeat(12)||blocked.join(",")!==String(p))throw Error(w);
}
```
