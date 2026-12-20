# One changed end of an even alternating tape forces a unit apex

The [period-three transport certificate](https://github.com/eliottcassidy2000/math/blob/d2d9375b5220144c61826652ec437f3a698dc5e8/research/gilbreath-unit-transport-period-three-and-prime-atlas.md) leaves one unmatched leaf between neighboring trees. Here is a different all-depth family, with a prime-wheel restriction on where it can be used.

Take an even length n=2m≥4 and half-gap word

    (x,a,b,a,b,...,a),  with |x−b|=1 and a≠b.

The unmodified word starts with b. In the two comparison trees of length n−1 it gives the opposite alternating phases. Because n−1 is odd and at least 3, these unordered trees are identical ([overlap-tree rigidity](https://github.com/eliottcassidy2000/math/blob/eee7d90da00116d73f93d093596f87790fedf74b/research/shannon-gilbreath-unordered-overlap-tree-rigidity-and-transport.md)). Changing the first b to x changes exactly one leaf in just the prefix tree: the left endpoint has Pascal multiplicity one. So the matching costs exactly one (the difference between the full leaf sums lower bounds its cost), and parity forces the depth-(n−1) apex to be exactly one. This works after reversal too and has no bound on a,b. The same scalar conclusion follows directly: at the first step the unmodified alternating row is constant, and an endpoint discrepancy of magnitude ≤1 remains confined to one endpoint at each subsequent step.

This is not a mirror roof on the raw tape. For n≥6 the inner alternating pairs contribute at least two reflected discrepancies; it is not period three either (the suffix already contains three or more alternating entries with unequal labels).

## What actual prime adjacency would cost

For a consecutive-prime realization above m (and above 3), the 2m primes belonging to the alternating suffix split into two m-term arithmetic progressions with step 2(a+b). If an odd prime ell≤m does not divide a+b, either progression covers all residues mod ell, contradicting primality. Thus the odd primorial through m divides a+b. When m≥3 the end mark gives a second residue condition. Let r be the residue mod 3 of the first prime in the suffix. The second prime has residue r+2a; since 3 divides a+b, distinct allowable residues imply b=r, unless both a and b vanish mod 3. In the latter case a suffix consisting of consecutive primes would not by itself rule out both gaps divisible by 3, so keep that branch separately:

* If b≠0 mod 3, the alternative x≡−b would make the preceding prime divisible by 3. Since |x−b|=1, this forces x≡0 mod 3.
* If b≡0 mod 3, then a≡0 mod 3 too; the preceding prime instead selects one of the two unit residues of x.

The unconditional condition here is the primorial divisibility of a+b; the end mark refines it by residue case. If all ordinary half-gaps are capped by H then the odd primorial through m is at most 2H for this family on primes above m. That restriction is on appearances of the certificate, not on general Gilbreath cones.

## Prime check through 20 million

Exact odd-prime sieve and literal pattern scan (count a window just once when either orientation works):

```js
const M=20000000,F=new Uint8Array(M+1);
for(let p=3;p*p<=M;p+=2)if(!F[p])for(let z=p*p;z<=M;z+=2*p)F[z]=1;
const P=[];for(let x=3;x<=M;x+=2)if(!F[x])P.push(x);
const G=Uint16Array.from(P.slice(1),(p,i)=>(p-P[i])/2), ans=[];
function yes(i,n,rev) {
 const r=j=>G[i+(rev?n-1-j:j)],a=r(1),b=r(2);
 if(a===b||Math.abs(r(0)-b)!==1)return false;
 for(let j=3;j<n;j++)if(r(j)!==(j%2?a:b))return false;
 return true;
}
for(let n=4;n<=18;n+=2){
 let count=0;
 for(let i=0;i+n<=G.length;i++)count+=+(yes(i,n,0)||yes(i,n,1));
 ans.push(count);
}
if(String(ans)!=="20452,68,0,0,0,0,0,0")throw Error(ans);
```

At length six, all 68 windows are outside the one-discrepancy reflection screen; one is 114743–114781 with half-gaps (3,4,2,4,2,4). No examples at lengths 8,10,...,18 in this finite scan. The unit certificate is exact whenever the pattern occurs, but does not establish that certificates at new depths appear or control the anchored prime-2 wall.
