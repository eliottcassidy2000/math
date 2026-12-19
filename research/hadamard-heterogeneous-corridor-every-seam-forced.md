# Every scoring seam can be necessary with just two primes

The [capacity-six seam witness](https://github.com/eliottcassidy2000/math/blob/ebe828035d079f3bf2c514ca5e0c34699d948fb5/research/moonshine-heterogeneous-corridor-compression-zero-loss-obstruction.md) has one prime change. There is no constant-size substitute for keeping those seams, even with two fixed primes and only two pinned vertices.

For every number h≥1 of edges, there is a pinned path of capacity N=O(h⁴), with marked demand only at its endpoints, that alternately scores the binary and ternary valuations of its binomial factors and has minimum loss zero. **Every** attaining allocation has h distinct cut masses. More generally, any allocation using at most K distinct cut masses has total loss at least ceil((h−K)/2). The same lower bound holds for any mixture of such allocations. This is a pinned path model, not a result about arbitrary winding, primes in intervals, or an absolute shtuka.

## Construction
Let A be the smallest power of 2 greater than h, and B the smallest power of 3 at least A. Let U=AB−1. Choose powers Q of 2 and R of 3 minimally greater than U. By CRT find N>U with N≡Q−A (mod Q), N≡R−B (mod R), and N≤U+QR. In base 2 the low digits of N below Q are zero through the A-place's predecessor and all 1 thereafter. In base 3 the low digits below R likewise are zero below B and all 2 thereafter. Thus for 1≤x≤U the binomial factor is a binary unit iff A divides x, and a ternary unit iff B divides x. This follows by the no-borrow criterion in subtracting x from N; higher digits of x vanish. These two unit sets are disjoint on [1,U], because the first positive common multiple is AB. The prime powers A and B are O(h), so N=O(h⁴).

Pin one unit on the left and N−U on the right, with free placement of the remaining U−1 units. The cut masses are precisely the nondecreasing integer sequences in [1,U], by placing successive mass differences at each vertex, and the leftover at the right. From x_0=0 choose the next strict multiple of A on odd edges and of B on even edges. Then x_i≤iB, so x_h≤hB<AB. This gives exact zero on every edge. In any zero-loss solution, two successive masses must differ because their prescribed prime-unit sets are disjoint. Monotonicity forces all h different. With at most K distinct masses, decompose into K'≤K constant runs. A run of length ℓ has at least floor(ℓ/2) charges, since it cannot be a unit for both primes. Summing gives the claimed ceil((h−K)/2) bound.

## Example and replay
At h=4, A=8,B=9,U=71,N=3960. Cut masses (8,9,16,18) attain zero. No plateau, however short, can occur in a zero allocation. The replay checks 6,398 cut masses for h≤16 directly by factorial valuations.

```js
function make(h){
 let A=1n,B=1n;while(A<=h)A*=2n;while(B<A)B*=3n;
 const U=A*B-1n;let Q=1n,R=1n;while(Q<=U)Q*=2n;while(R<=U)R*=3n;
 let N=Q-A;while(N%R!==R-B)N+=Q;if(N<=U)N+=Q*R;
 let x=0n,S=[];for(let j=0;j<h;j++){const q=j%2?B:A;x=(x/q+1n)*q;S.push(x)}
 return {A,B,N,U,S};
}
function v(N,x,p){let z=0n,y=N-x;while(N){N/=p;x/=p;y/=p;z+=N-x-y}return z;}
function audit(){let checked=0;for(let h=1;h<=16;h++){
 const {A,B,N,U,S}=make(h);
 for(let x=1n;x<=U;x++){
  if((v(N,x,2n)===0n)!==(x%A===0n)||(v(N,x,3n)===0n)!==(x%B===0n))throw Error("Lucas");
  checked++;
 }
 for(let j=0;j<h;j++)if(S[j]>U||v(N,S[j],j%2?3n:2n)!==0n)throw Error("construction");
 }return checked;
}
console.log(audit(),make(4));
```
