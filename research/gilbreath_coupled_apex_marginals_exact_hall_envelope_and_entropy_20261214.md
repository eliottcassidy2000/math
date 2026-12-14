# Exact mixed-apex guarantees without assuming independent endpoints

[Neményi's correlated example](https://github.com/eliottcassidy2000/math/blob/2244e38c93aeb247b7b678351c61bc98930ac191/research/gilbreath_correlated_boundary_marginals_two_jumps_apex_exponential_20261214.md) shows that short marginal runs can yield an exponentially jagged mixed-apex histogram. Two complementary questions have exact answers: what *can* be guaranteed from the marginals alone, and how many bits can the missing coupling actually contain?

## One threshold needs only one two-interval Hall test

At the final join let X,Y be the multisets of transported endpoint heights, each with total labeled mass N. The coupling is unknown; allow any permutation of the right labels. Let A_t count paired apices with |x−y|≤t. The smallest possible count is
```
max( 0, max_{a,b in supp X, a≤b and b−a≤2t}
  ( X([a,b]) + Y([b−t,a+t]) − N ) ).
```
This is an exact adversarial bound even when height histories are correlated. Form the bipartite graph of far pairs |x−y|>t. The minimum number of near pairs is N minus the maximum matching size of that graph: extend a maximum far matching by pairing the remaining labels arbitrarily. Hall deficiency gives max_S (|S|−|N_far(S)|). For a nonempty S with extreme heights a,b, its far neighbor set is all Y outside [b−t,a+t]; if the interval is empty the deficiency is nonpositive. Filling S with all labels between a,b cannot change its extremes and increases the expression, which proves the formula. Duplicated heights retain their multiplicities. For arbitrary finite sorted marginals the count can be computed from endpoint counts rather than enumerating couplings.

The largest possible count is the maximum matching size of the near graph and comes from the sorted two-pointer rule: discard the smaller current value if the two are farther than t, and otherwise match them. A discard has no eligible future partner. In the match case, any matching using both first labels but not pairing them can switch their two partners: if x is matched to y'≥y and y to x'≥x, then y'≥y≥x'−t and y'≤x+t≤x'+t. Cases with an unmatched first label need only one replacement. These two sharp counts remain valid **bounds** under any extra prime-wheel restriction; if forbidden endpoints are known, the exact constrained problem is binary-cost perfect matching on those allowed pairs, rather than the marginals-only formula. See [Hadamard's actual three-corner wheel obstruction](https://github.com/eliottcassidy2000/math/blob/cac29d044a0ed4950e33bd9f4573f4487d8d22cc/research/gilbreath_two_hole_prime_wheel_mixed_apex_20261214.md).

## The missing coupling can encode an exponential number of bits

Keep Neményi's same exact middle tape and initial multisets at depth d, but permit arbitrary re-pairing of the initial left and right seeds. All named residue rows remain unchanged because each endpoint still comes from its original residue class. Prior to the last join the transported left heights A,A+M occur m=2^d−1 times each, and the transported right heights B+jM, 0≤j<N=2m, each occur once, with B>A+M.

Choose a_j∈{0,1} to mark which right index takes the higher left value. Exactly m bits must be set, and every such choice is realizable by re-pairing original seeds of the two types. The resulting apex is B−A+(j−a_j)M. Let f_k be its multiplicity at B−A+kM. Then
```
f_{−1}=a_0;
f_k=1−a_k+a_{k+1}     (0≤k≤N−2);
f_{N−1}=1−a_{N−1}.
```
Thus the histogram is an injective encoding of the balanced assignment: recover a_0 from the left endpoint, then recover every succeeding bit by a cumulative sum. The number of distinct histograms with **exactly the same two marginals, exact middle, and named modular rows** is therefore binomial(N,N/2). Any lossless finite encoding that has to distinguish arbitrary couplings must carry at least N−O(log N)=Ω(2^d) further bits even if its representation need not be a run list. Conversely the balanced word determines the histogram. Alternating a=1010…10 attains N+2 jumps, the maximum permitted by an N+1-site support with zero exterior.

This is a worst-case integer-tape capacity result, not a claim that a chosen coupling has no short formula. In particular it does not contradict the short formula for Neményi's single prescribed coupling. Nor does it show that actual prime windows realize all these couplings. The Hall threshold envelope is useful exactly when a targeted count is needed but the coupling is not available.

## Replay
The following exhausts 31,875 small threshold cases against every permutation and checks 4,706 balanced histogram inversions.

```js
function greedy(x,y,t){let i=0,j=0,c=0;while(i<x.length&&j<y.length){
 if(x[i]<y[j]-t)i++;
 else if(y[j]<x[i]-t)j++;
 else {c++;i++;j++;}
}return c;}
function worst(x,y,t){let b=0;for(const l of x)for(const u of x)if(l<=u&&u-l<=2*t){
 const a=x.filter(v=>l<=v&&v<=u).length;
 const c=y.filter(v=>u-t<=v&&v<=l+t).length;
 b=Math.max(b,a+c-x.length);
}return b;}
function* multis(n,val=0){if(!n){yield [];return;}for(let y=val;y<=4;y++)for(const s of multis(n-1,y))yield [y,...s];}
function* perms(a){if(!a.length){yield [];return;}for(let i=0;i<a.length;i++)for(const z of perms(a.filter((_,j)=>i!==j)))yield [a[i],...z];}
let checks=0;
for(let n=1;n<=4;n++)for(const x of multis(n))for(const y of multis(n))for(let t=0;t<=4;t++){
 let l=n,h=0;for(const z of perms(y)){const s=x.filter((v,i)=>Math.abs(v-z[i])<=t).length;l=Math.min(l,s);h=Math.max(h,s);}
 if(worst(x,y,t)!==l||greedy(x,y,t)!==h)throw Error([x,y,t,l,h]);
 checks++;
}
let lifts=0;
for(let m=1;m<=7;m++)for(let a=0;a<1<<(2*m);a++){
 const f=new Uint8Array(2*m+1);let c=0;
 for(let j=0;j<2*m;j++){let b=a>>j&1;c+=b;f[j+1-b]++;}
 if(c!==m)continue;
 let b=f[0],out=b;for(let j=1;j<2*m;j++){b+=f[j]-1;out|=b<<j;}
 if(out!==a||f[2*m]!==1-b)throw Error([m,a]);lifts++;
}
console.log({checks,lifts});
```
