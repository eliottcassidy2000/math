# The two shortest Collatz mark legs cannot be glued in 61 moves

The [40-move two-word classification](./collatz-mixed-144-marks-sharp-40-move-join.md) leaves A and B. B terminates at square phase 0 mod 5 and neither [21-move continuation](./collatz-144-1440-sharp-two-halving-square-mark-pell-seams.md) accepts it. A passes that read, but its classified integral Pell orbits force the terminal square v² to 1 mod 11 and mod 13. The first continuation 32768w²=729v²+476 then requires w²=6 mod 13; the second 16384w²=2187v²+373 requires w²=6 mod 11. Both are impossible. In particular a free local triple-square solution at 11 does not suffice: the second word passes at 11 if not confined to the two actual A residue orbits.

So none of the four shortest+shortest chains occurs. The least time for a mixed three-mark chain is at least 62 ordinary moves. This does not imply a cycle exclusion.

```js
for (const p of [11n,13n]) {
  const M=4096n*p, mod=x=>(x%M+M)%M;
  const f=([a,b],[x,y])=>[mod(a*x+1407n*b*y),mod(a*y+b*x)];
  const pow=t=>{let r=[1n,0n],s=[3751n,100n];
    for(;t;t>>=1){if(t&1)r=f(r,s);s=f(s,s);} return r;};
  if(pow(6718464).join()!=="1,0")throw Error("nonreturning unit");
  for(const [x,t] of [[60165n,3069924],[-60165n,3648540]]){
    const [,Y]=f([x,2768n],pow(t));
    if(Y%4096n || (Y/4096n)**2n%p!==1n)throw Error("bad terminal phase");
  }
}
for(const [B,A,p] of [[32768,1205,13],[16384,2560,11]]){
 if((B*6-A)%p || Array.from({length:p},(_,x)=>x*x%p).includes(6))throw Error("square veto");
}
```
