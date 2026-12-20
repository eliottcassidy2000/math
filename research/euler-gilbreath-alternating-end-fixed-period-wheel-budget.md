# The alternating end splice has a sharp fixed-period wheel budget

This compares the [two-track unit certificate](https://github.com/eliottcassidy2000/math/blob/afc0ce0ec7d4ab32d8e51aef023eb987ea542252/research/euler-gilbreath-one-ended-alternating-unit-transport.md) to the [three-track inverse fence](https://github.com/eliottcassidy2000/math/blob/077e1b1b997440605d0e1d2981ea85fadea36a85/research/gilbreath-period-three-wheel-inverse-fence.md). Here the word has length 2m, starting with x and then an alternating suffix a,b,...,a; a,b are distinct positive integers, x=b±1 is positive, and S=a+b.

The candidates after the first gap are two m-term tracks with common step S in half-gap coordinates. Use the first candidate after that gap as origin. If p is an odd prime not dividing S, normalize by S. The two tracks start at 0 and A=a/S. Put η=p−m. For p≤m the full track excludes primality above p. For p>m the common omitted residues have form −i=A−j with 1≤i,j≤η. The named predecessor is at −x/S=−1+A∓1/S. It fills exactly the hole with j=1±1/S (mod p), if there is such a hole. Thus for a fixed a,b,x the wheel test is:
 
    choose j in [1,η] with (j−A mod p) in [1,η]
    and j not congruent to 1+(x−b)/S (mod p).

If p divides S the two tracks and predecessor occupy at most three residues, so only p=3 needs a separate direct check. In particular at the tight prime p=m+1 with p not dividing S, η=1, so admissibility is **equivalent to a≡0 mod p**; the predecessor cannot fill that sole common hole because x−b=±1. This is a necessary constraint on the *named gap*, even though there is no inverse condition on S alone for two tracks. At m=10 and S=105 it forces a to be a multiple of 11; the closest eligible a in the complete wheel is 66, not 55.

## Exact minimum largest half-gap

The table entries minimize max(a,b,x) over all admissible words and both end marks. Equality is a wheel witness, not a consecutive-prime example.

| m | minimum height | period sum S | one (a,b,x) |
|---:|---:|---:|---|
| 2 | 3 | 4 | (3,1,2) |
| 3 | 4 | 6 | (4,2,3) |
| 4 | 5 | 9 | (5,4,3) |
| 5 | 8 | 15 | (8,7,6) |
| 6 | 9 | 15 | (7,8,9) |
| 7 | 54 | 105 | (51,54,53) |
| 8 | 54 | 105 | (54,51,50) |
| 9 | 55 | 105 | (50,55,54) |
| 10 | 66 | 105 | (66,39,38) |
| 11 | 582 | 1155 | (574,581,582) |
| 12 | 597 | 1155 | (559,596,597) |
| 13 | 7509 | 15015 | (7506,7509,7508) |
| 14 | 7509 | 15015 | (7506,7509,7508) |
| 15 | 7510 | 15015 | (7510,7505,7506) |
| 16 | 7514 | 15015 | (7514,7501,7500) |
| 17 | 127632 | 255255 | (127623,127632,127631) |

For each row the listed witness sets an upper cap H. To prove minimality it is enough to inspect S≤2H over multiples of the odd primorial through m, and a in [max(1,S−H), min(H,S−1)], with both x tests. A wheel need only be checked through 2m+1, the number of positions. Larger primes cannot be covered by all positions. The following replay proves both sides.

```js
const cert=[[2,3,4,3,1,2],[3,4,6,4,2,3],[4,5,9,5,4,3],[5,8,15,8,7,6],[6,9,15,7,8,9],[7,54,105,51,54,53],[8,54,105,54,51,50],[9,55,105,50,55,54],[10,66,105,66,39,38],[11,582,1155,574,581,582],[12,597,1155,559,596,597],[13,7509,15015,7506,7509,7508],[14,7509,15015,7506,7509,7508],[15,7510,15015,7510,7505,7506],[16,7514,15015,7514,7501,7500],[17,127632,255255,127623,127632,127631]];
const ps=[];for(let p=3;p<=67;p+=2)if(ps.every(q=>p%q))ps.push(p);
function ok(m,a,b,x){for(const p of ps){if(p>2*m+1)break;
 let seen=new Set([0]),z=x%p;seen.add(z);
 for(let j=1;j<2*m&&seen.size<p;j++){z=(z+(j%2?a:b))%p;seen.add(z);}
 if(seen.size===p)return false;
}return true;}
for(const [m,H,S,A,B,X] of cert){
 if(A+B!==S||A===B||Math.abs(X-B)!==1||Math.max(A,B,X)!==H||!ok(m,A,B,X))throw Error('witness '+m);
 const M=ps.filter(p=>p<=m).reduce((u,p)=>u*p,1);
 for(let s=M;s<=2*(H-1);s+=M)for(let a=Math.max(1,s-H+1);a<=Math.min(s-1,H-1);a++){
  let b=s-a;if(a===b)continue;
  for(const x of [b-1,b+1])if(x>0&&x<H&&ok(m,a,b,x))throw Error('cheaper '+m);
 }
}
```

At m=17 the alternating template already requires a half-gap of 127,632, but the three-track template at k=17 requires 1,446,528 and has a different depth. Compare mechanisms, not just the two heights: the first forces a named alternating gap into a congruence class, the second can reject the entire period before choosing the gaps.
