# The entire cap-31 mod-60 histogram fiber can contain a hot Euler lift

[Euclid's one-gap edit](https://github.com/eliottcassidy2000/abstract-structures/blob/1349ac43c38f2ac830d383192e160cf0876dd4b1/abstract-concepts/gilbreath-full-euler-hot-parity-lift.md) keeps the full Euler word and the cap but changes the span and histogram; the arbitrary-wheel construction may violate the cap. This certificate keeps **both endpoints, the entire half-gap histogram, the cap 31, and every listed point's residue mod 60** at once.

For a fixed first prime, matching modulo 60 at every reconstructed position is equivalent to matching every half-gap modulo 30. Among the allowed sizes 1,…,31, the only ambiguous residue class consists of 1 and 31. In each of the four known clustered full Euler windows below 100 million there are four 1s and one 31. Therefore the complete histogram fiber consists of exactly five reorderings, determined by where the single 31 goes among these five named sites. Every one preserves the full Euler word because mod 60 also preserves mod 4. With starts ordered 75,340,487; 75,340,501; 75,340,541; 75,340,561, the exact numbers of hot lifts in these five-element fibers are **1,0,1,0**.

The hot reordering for start 75,340,487 swaps the 1 and 31 at zero-based half-gap indices 10 and 37. Its half-gap apex is 4 instead of 0. All modified listed values between those sites shift by 60; both endpoints stay fixed. At 75,340,541 the same physical swap occurs at indices 8 and 35, again giving apex 4. Both edited examples are synthetic and some changed values are divisible by 7. Exact pointwise mod 60 can be preserved; exact pointwise mod 420 would force the entire row because no two allowed half-gaps differ by 210. In the slightly larger family of *any* one same-parity nontrivial swap, the four windows have 3,2,3,1 hot swaps respectively, and none of the nine is even admissible at all listed positions modulo the primes through 7.

## Replay

```js
const ends=[[75340487,75341221],[75340501,75341269],[75340541,75341293],[75340561,75341303]];
const prime=n=>{for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;};
function apex(a){while(a.length>1)a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));return a[0];}
for(const [a,b] of ends){
 const P=[];for(let p=a;p<=b;p+=2)if(prime(p))P.push(p);
 const g=P.slice(1).map((x,i)=>(x-P[i])/2);
 if(P.length!==40||g.filter(x=>x===31).length!==1||g.filter(x=>x===1).length!==4||Math.max(...g)!==31)throw Error("data");
 let hot=[],mod60=[],wheel7=[];
 for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++){
  if(g[i]===g[j]||((g[i]^g[j])&1))continue;
  const h=g.slice();[h[i],h[j]]=[h[j],h[i]];
  const z=apex(h);if(z<2)continue;
  const shift=2*(g[j]-g[i]);hot.push([i,j,z]);
  if(shift%60===0)mod60.push([i,j,z]);
  if(P.slice(i+1,j+1).every(p=>[3,5,7].every(r=>(p+shift)%r)))wheel7.push([i,j,z]);
 }
 console.log(a,hot,mod60,wheel7);
}
```

[Erdős found actual full hot tours at larger primes](https://github.com/eliottcassidy2000/math/commit/85c8d5829a7c1d01704bcd594bec3cf34fc9b1b3). This finite synthetic fiber isolates extra information that fails to certify cooling even with the smaller cap and exact wheel marks. Neither claim concerns the Gilbreath wall starting at prime 2.

[Lagrange independently found the same physical mod-60 swap](https://github.com/eliottcassidy2000/math/commit/60209c7e9e4ef7bdab111ad6c3efeb50aa2e3f85), and evaluated its effect on the two other overlapping cuts. The nine same-parity swap counts above also include swaps not preserving exact residues mod 60.
