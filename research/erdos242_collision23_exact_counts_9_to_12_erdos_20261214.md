# The hard 11→23 companion row never has exactly ten decompositions

**PROVED, complete classification for counts 9–12.** Take a prime \(P>23\) with \(P\equiv1\bmod840\) and \(P\equiv-1\bmod(11\cdot23)\), and write \(X=(P+23)/4=2^h3^u11^v W\), \(\gcd(W,66)=1\). Then the row at X has the following exact small count possibilities. This extends the [six floor and seven/eight classification](https://github.com/eliottcassidy2000/math/blob/85eb223ded890e60fd60b5e420885c16262132ce/research/erdos242_collision_11_23_sharp_six_floor_20261214.md). It distinguishes complete support from a programmed positive-count family.

| Full count | \((h,u,v)\) | Allowed W | Actual P witness |
|---|---|---|---:|
| 9 | (1,2,1) | prime q≡752 mod 805 | 15259441 |
| 9 | (2,1,1) | prime q≡323 mod 805 | 13771801 |
| 10 | none | none | none |
| 11 | (1,1,2) | prime q≡571 mod 805 | 1658161 |
| 11 | (1,3,1) | prime q≡519 mod 805 | 16534561 |
| 12 | (1,1,3) | prime q≡491 mod 805 | 324263521 |
| 12 | (2,2,1) | prime q≡376 mod 805 | 24822841 |
| 12 | (1,1,1) | two distinct primes q,s≡18 mod 23, with qs≡16 mod35 | 37786561 |

All entries are equivalences **among prime inputs on the stated phase**. For the last row a witness uses 41 and 3491. Conditional on Dickson there are infinitely many primes on every listed stratum (for the last row one may fix the factor 41). The nonoccurrence of ten and all examples are unconditional.

## Bounding the unseen shape before enumerating

Use the [Atlas distinction between occupied states and their actual fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos242-companion-neutral-fiber-all-phase.md). In the cyclic units mod 23, take 11 as generator. Prime exponents on P,2,3,11 contribute \(11x+10y+14w+j\) mod 22, with \(x\in[-1,1],y\in[-h,h],w\in[-u,u],j\in[-v,v]\). Let H be the count deck, and set \(B=H(11)/2\). It is the contribution of the centered cofactor ratio 1.

At baseline \((1,1,1)\), \(B=2\) and **every** H-entry is at least one. Enlarging the box preserves both lower bounds. Each nontrivial reciprocal pair among the \(\tau(W^2)\) centered cofactor ratios contributes exactly one corresponding H-entry to the unordered count. Thus count ≤12 forces
\[
 \tau(W^2)\le 21.
\]
There are only the shapes \(W=1,\ q^e\ (1\le e\le10)\), or \(q s^e\) with \(q\ne s\) prime and \(1\le e\le3\). The monotone B already exceeds 12 at \((11,1,1),(1,11,1),(1,1,10)\), so no larger forced exponent in any coordinate can occur. The exact full count for a candidate shape is the finite convolution with H, divided by two; collision of residue labels retains multiplicity.

The cofactor's exponent is \(13-10h-14u-v\bmod22\). After enumerating those candidate exponent lists, impose \(X\equiv6\bmod210\), equivalently \(W\equiv(2^h3^u11^v/6)^{-1}\bmod35\), and the input-prime condition. In particular the only smooth count-ten candidates are \(P=577345\) and \(P=12649\), neither in the hard progression. No nonsmooth box has count ten. The replay checks the **whole** finite list of shape and log data before the final congruence; the remaining CRT step gives the prime classes in the table. For the conditional statement fix the congruence on the free prime q mod 805 (or the remaining factor when \(W=41s\)). Its form and P's form are units at 5,7,23. At primes dividing the frozen factor or \(4\cdot2^h3^u11^v\), P is congruent to −23 and nonzero except at 23 already checked. Thus 2 is covered and remaining primes exclude at most two roots: the two forms are admissible. This is [Dickson's one-variable prime-tuple problem, not a consequence of finite-complexity linear forms](https://annals.math.princeton.edu/2010/171-3/p08).

~~~js
const mod=(x,p)=>(x%p+p)%p;
function H(h,u,v){
 const S=Array(22).fill(0);
 for(let x=-1;x<=1;x++)for(let y=-h;y<=h;y++)
 for(let w=-u;w<=u;w++)for(let j=-v;j<=v;j++)S[mod(11*x+10*y+14*w+j,22)]++;
 return S;
}
const B=(...v)=>H(...v)[11]/2;
if(Math.min(B(11,1,1),B(1,11,1),B(1,1,10))<=12||B(1,1,1)!==2||Math.min(...H(1,1,1))!==1)throw Error("box limits");
const list=[], ring=(e,g)=>Array.from({length:2*e+1},(_,i)=>(i-e)*g);
for(let h=1;h<11;h++)for(let u=1;u<11;u++)for(let v=1;v<10;v++){
 const J=H(h,u,v), t=mod(13-10*h-14*u-v,22);
 const count=E=>E.reduce((a,b)=>a+J[mod(11-b,22)],0)/2;
 const save=(shape,e,g,j,c)=>{if(c<=12)list.push([h,u,v,shape,e,g,j,c].join(","));};
 if(t===0)save("smooth",0,0,0,count([0]));
 for(let e=1;e<=10;e++)for(let g=0;g<22;g++)if(mod(e*g,22)===t)
  save("one",e,g,0,count(ring(e,g)));
 for(let e=1;e<=3;e++)for(let g=0;g<22;g++){
  const j=mod(t-e*g,22);if(e===1&&j>g)continue;
  save("two",e,g,j,count(ring(e,g).flatMap(x=>[x-j,x,x+j])));
 }
}
const want=[
"1,1,1,one,1,10,0,6","1,1,1,one,2,5,0,8","1,1,1,one,2,16,0,7","1,1,1,two,1,16,16,12",
"1,1,2,one,1,9,0,11","1,1,3,one,1,8,0,12","1,2,1,one,1,18,0,9","1,3,1,one,1,4,0,11",
"1,8,1,smooth,0,0,0,10","2,1,1,smooth,0,0,0,3","2,1,1,one,1,0,0,9","2,2,1,one,1,8,0,12",
"4,1,3,smooth,0,0,0,12","5,2,1,smooth,0,0,0,10"];
if(list.sort().join(";")!==want.sort().join(";"))throw Error(list);
const prime=p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>1;};
const L=Array(23).fill(-100);for(let x=1,j=0;j<22;j++,x=x*11%23)L[x]=j;
for(const [h,u,v,qs,expected] of [
 [1,2,1,[19267],9],[2,1,1,[26083],9],[1,1,2,[571],11],[1,3,1,[6959],11],
 [1,1,3,[10151],12],[2,2,1,[15671],12],[1,1,1,[41,3491],12]
]){
 const W=qs.reduce((x,y)=>x*y,1),P=4*2**h*3**u*11**v*W-23;
 if(!prime(P)||!qs.every(prime)||P%840!==1||P%(11*23)!==11*23-1)throw Error("input");
 const E=qs.reduce((A,q)=>A.flatMap(a=>[a-L[q%23],a,a+L[q%23]]),[0]);
 const C=E.reduce((a,t)=>a+H(h,u,v)[mod(11-t,22)],0)/2;
 if(C!==expected)throw Error("count");
}
~~~
