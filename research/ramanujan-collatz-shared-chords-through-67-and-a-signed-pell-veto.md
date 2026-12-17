# No double-square shared join through 67, and another global chord veto

On the two retained first-thirteen Collatz branches, the only overlapping ordinary fresh-join cylinders through reverse length **67** are still the two 5/12 cylinders on branch 12. Both cylinders are killed for the joint square gate by the [integral Pell obstruction](https://github.com/eliottcassidy2000/math/blob/1df3f1ee0f057014879f198803c008a23ae0598c/research/collatz-65-first-shared-square-chords-integral-pell-obstruction.md). No extra prime sieve is being used to claim the underlying ordinary joins are absent. The [original exact census](https://github.com/eliottcassidy2000/math/blob/146ded5547f82be7a204455fbf3ceac952186b08/research/fermat-collatz-first-thirteen-sharp-65-shared-cylinder-two-chords.md) can be rerun at budgets 66 and 67 by replacing its final test loop with:

```js
for (const d of [66,67]) {
 const a=audit(d,12,real), b=audit(d,14,real);
 if(b.length||a.length!==2||a.some(q=>q[0]!==5||q[1]!==12)||
    a.map(q=>q[4][0]).sort().join()!=="195256728181,259479247267")
   throw Error("new overlap");
}
```

## Branch 14, landings 5 and 8: unsigned tails pass, but the determinant sign fails

The next prospective pair on the other branch can be removed **before testing any overlap**. Its two chords are (113x+85)/32 and (985x+1085)/256. Eliminating x gives
`985a²−904b²=−1215`. Multiplying by 985 and taking X=985a, Y=2b gives the relaxed norm
`X²−222610 Y²=−1196775`. Even this relaxed norm has no integer solution. This is a distinct global mechanism from landings 5/12: **every surviving root matches the principal continued-fraction cycle, but only with determinant +1**, whereas the negative norm requires determinant −1.

To remove the square factors in 1196775=3^5·5²·197, enumerate g=gcd(X,Y) in {1,3,9,5,15,45}, and divide X,Y by g, the norm by g². A primitive solution has Y invertible mod m, the remaining positive norm magnitude: if a prime divides m and Y it also divides X. Thus z=X/Y mod m is a root of D=222610. The matrix of the [5/12 construction](https://github.com/eliottcassidy2000/math/blob/1df3f1ee0f057014879f198803c008a23ae0598c/research/collatz-65-first-shared-square-chords-integral-pell-obstruction.md) would take s=√D to t=(z+s)/m with determinant −1.

For g=1,3,9 the root list is empty. For the other three, the table records one pair of matching complete quotients, indexed from zero:

| g | m | centered root z | indices (t,s) |
|--:|--:|--:|--:|
| 5 | 47871 | −7486 | 7,63 |
| 5 | 47871 | 7486 | 3,7 |
| 15 | 5319 | −2167 | 3,9 |
| 15 | 5319 | 2167 | 11,1 |
| 45 | 591 | −197 | 1,45 |
| 45 | 591 | 197 | 0,26 |

Each pair gives a determinant +1 transformation because every Gauss step has determinant −1, as in [Bengoechea's explicit matrix form of Serret's theorem](https://arxiv.org/pdf/1301.5944#page=2). Any competing transformation differs by an integral Möbius stabilizer of s, of the form [[a,Db],[b,a]]. Its determinant is a Pell norm. The principal period is 70, so the classical parity criterion forbids negative Pell; no stabilizer can flip the sign. Therefore all six roots fail, irrespective of sign conventions for X,Y.

The original branch conic *does* pass at every prime. At 2 the marked x with progression parameter 0 gives both chord units 1 mod 8. At 3 both are 1 mod 3. At other primes x is free in the branch progression, and reconstructible from one chord by a unit coefficient. Away from 5,113,197, the odd-prime norm form is smooth and represents the nonzero right side. At 113 and 197 smooth witnesses are (95,0) and (196,24) modulo the respective primes. At 5 impose b=5b', divide the original equation by 5, and use the smooth root (a,b')=(1,0) mod 5. Thus the missing sign is not a skipped prime-power check or a seed height issue.

## Exact signed-cycle replay

```js
const D=222610n,F=471n,M=1196775n;
if(F*F>=D||(F+1n)**2n<=D)throw Error("floor");
function mod(x,p){return (x%p+p)%p;}
function trace(P,Q){
 const a=[],S=new Map;
 while(!S.has(P+":"+Q)){
  if(!Q||(D-P*P)%Q)throw Error("state");
  const k=P+":"+Q;S.set(k,a.length);a.push(k);
  let n=P+F+(Q<0n?1n:0n),b=(n-mod(n,Q<0n?-Q:Q))/Q;
  P=b*Q-P; Q=(D-P*P)/Q;
 }
 return [a,a.length-S.get(P+":"+Q)];
}
function roots(m){
 let R=[0n],K=1n;
 for(const p of [3n,5n,197n]){
  let q=1n;while(m%(p*q)===0n)q*=p;if(q===1n)continue;
  let c=[];for(let z=0n;z<q;z++)if(!mod(z*z-D,q))c.push(z);
  let u=1n;while(K*u%q!==1n)u++;
  R=R.flatMap(r=>c.map(z=>r+K*mod((z-r)*u,q)));K*=q;
 }
 if(K!==m)throw Error("factor");
 return R.map(z=>2n*z>m?z-m:z).sort((a,b)=>a<b?-1:a>b?1:0);
}
const [s,period]=trace(0n,1n);if(period!==70)throw Error("period");
let a=[];
for(let g=1n;g*g<=M;g++){
 if(M%(g*g))continue;
 let m=M/(g*g),line=[];
 for(const z of roots(m)){
  const [t]=trace(z,m);
  const i=t.findIndex(q=>s.includes(q)),j=s.indexOf(t[i]);
  if(i<0||j<0||(i+j)%2)throw Error("signed match");
  line.push([Number(z),i,j]);
 }
 a.push(line);
}
if(JSON.stringify(a)!=="[[],[],[[-7486,7,63],[7486,3,7]],[],[[-2167,3,9],[2167,11,1]],[[-197,1,45],[197,0,26]]]")throw Error("ledger");
```
