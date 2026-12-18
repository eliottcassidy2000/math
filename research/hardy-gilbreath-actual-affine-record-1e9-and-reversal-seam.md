# Actual affine-gap records through a billion, and the exact reversal seam

The [71-gap ceiling below 4×10^18](https://github.com/eliottcassidy2000/math/blob/6f5c1a3e4fa0e031070cddd23581ce9d7dd30630/research/hardy-gilbreath-affine-no-nine-blocks-through-4e18.md) is an exclusion bound, not a record. In a separate **exhaustive actual-prime sieve through 10^9**, the longest depth-six affine runs have only **nine gaps**, attained exactly 11 times: eight increasing and three decreasing. Not one reached a tenth gap.

The class is the same: the first eight full gaps use two distinct even heights u<v, the little-endian mask b has odd weight in each parity quartet, and thereafter each revisit to a phase adds the same nonzero even drift a. The sieve includes every starting prime and ends all counted runs at or below the cutoff. It is independent of the cap-1,476 lift and scores actual consecutive prime gaps throughout, not merely the primality of selected polynomial endpoints.

| start | end | a | u | v | mask |
|---:|---:|---:|---:|---:|---:|
| 41609371 | 41609459 | 10 | 6 | 12 | 46 |
| 41667347 | 41667433 | 2 | 6 | 12 | 163 |
| 77260423 | 77260571 | 22 | 6 | 24 | 58 |
| 89089447 | 89089543 | 18 | 6 | 12 | 116 |
| 123706273 | 123706417 | 6 | 12 | 18 | 23 |
| 124719559 | 124719649 | -6 | 6 | 12 | 237 |
| 228403577 | 228403717 | 38 | 6 | 18 | 116 |
| 358673149 | 358673281 | -6 | 12 | 18 | 101 |
| 400461079 | 400461209 | -2 | 12 | 18 | 178 |
| 832465169 | 832465267 | 2 | 6 | 12 | 237 |
| 971639497 | 971639609 | 10 | 6 | 18 | 116 |

First increasing witness: (6,12,12,12,6,12,6,6,16), starting at 41,609,371. First decreasing witness: (12,6,12,12,6,12,12,12,6), starting at 124,719,559. Direct trial division over each entire listed interval independently confirmed every one of the 11 words.

## The alignment obstruction under reversal

For length n=8L+r≥9, the reverse always obeys the bare recurrence g'_(j+8)−g'_j=−a. This is not sufficient for it to be in the same marked family. If r=0, reversal is always legal. For r>0, split the original eight-phase word into its first r phases S and the remaining 8−r phases C. After subtracting a common shift, the first block of the reversal is the reverse of C followed by the reverse of S+a. Its exact criterion is:

* For r=2 or 6, it is legal exactly when S and C are both constant and their values after shifting S are distinct.
* For r=4, it is legal exactly when one of S,C is constant and the other mixed, and the shifted and unshifted lists together contain exactly two heights.
* For odd r it is never legal.

If both pieces are mixed, their two-value sets cannot agree after a nonzero translation. If both are constant with distinct output values, parity-quarter weight is the same as for the initial mask up to reflection and possibly swapping both colors; the two adjacent constant pieces can have odd weights on both parity quartets only at r=2 or 6. If precisely one piece is constant, it must align with a value from the mixed piece. A nonzero drift makes that alignment flip its color compared to the rotated original mask, up to a global complement. Both quartets must receive an even number of flips. A consecutive proper piece can do so precisely when it has length four. This proves the criterion. In particular a legal nine-gap word **never** gives an opposite-drift legal nine-gap word by reversing it, unlike a complete-block word. Checked 100,974 signed synthetic words against direct reversing and refitting.

## Exact scan

The odd-only segmented Eratosthenes sieve counted 50,847,534 primes through 10^9 and 5,761,455 through 10^8. Consecutive gap state passes across segment boundaries. For each gap index j≥8, compute a_j=g_j−g_(j−8). If a_j≠0 and the previous eight gaps have the correct two-height mask, this starts a legal nine-gap run. Such a run extends by one exactly when the next a_j agrees; every run of length at least nine is found by this test. The exhaustive scan counted four such starts through 10^8 (all increasing), and the eleven listed through 10^9.

Replay (JavaScript, no libraries):
```js
function census(X) {
 const primes=[], z=new Uint8Array(Math.floor(Math.sqrt(X))+1);
 for(let p=2;p<z.length;p++)if(!z[p]){if(p>2)primes.push(p);for(let j=p*p;j<z.length;j+=p)z[j]=1;}
 const gaps=new Int32Array(16), starts=new Float64Array(16), pref=[[],[]], ex=[[],[]];let prev=2,j=-1,active=[],old=0,total=1, counts=[0,0], sample={};
 const rec=[]; const B=1<<22;for(let lo=3;lo<=X;lo+=2*B){
  let N=Math.min(B,Math.floor((X-lo)/2)+1),hi=lo+2*(N-1),s=new Uint8Array(N);
  for(const p of primes){if(p*p>hi)break;let l=Math.max(p*p,Math.ceil(lo/p)*p);if(l%2===0)l+=p;
   for(let t=(l-lo)/2;t<N;t+=p)s[t]=1;
  }
  for(let i=0;i<N;i++)if(!s[i]){
   const p=lo+2*i;total++;j++;let g=p-prev;gaps[j&15]=g;starts[j&15]=prev;prev=p;
   if(j<8)continue;
   const a=g-gaps[(j-8)&15];
   if(a!==old){active=[];old=a;}
   if(!a)continue;
   const k=Number(a>0);
   if(active.length)for(let o of active){let n=j-o.s+1;pref[k][n]=(pref[k][n]??0)+1;if(n>=ex[k].length)ex[k][n]=ex[k][n]??[o.A,p,o.a,o.u,o.v,o.b];}
   let mn=Infinity,mx=0;
   for(let t=j-8;t<j;t++){let v=gaps[t&15];if(v<mn)mn=v;if(v>mx)mx=v;}
   if(mn===mx)continue;
   let b=0,x=0,y=0,ok=true;
   for(let t=0;t<8;t++){let h=gaps[(j-8+t)&15];if(h===mn)continue;if(h!==mx){ok=false;break;}b|=1<<t;if(t&1)y^=1;else x^=1;}
   if(!ok||!x||!y)continue;
   let o={s:j-8,A:starts[(j-8)&15],a,u:mn,v:mx,b};active.push(o);counts[k]++; rec.push([o.A,p,a,mn,mx,b]);
   pref[k][9]=(pref[k][9]??0)+1;if(!ex[k][9])ex[k][9]=[o.A,p,a,mn,mx,b];
  }
 }
 return {X,total,counts,pref,ex,rec};
}
console.log(census(1000000000));
```

The reversal obstruction concerns a marked phase chart; the observed positive/negative imbalance is only an exact finite census, not an asymptotic sign-frequency law. None of this bounds arbitrary nonaffine runs or the Gilbreath leading wall.
