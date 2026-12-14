# Every sufficiently large short prime interval contains an odd cell in each fixed Gilbreath row

**Theorem.** Fix a maximum half-gap difference depth D and any epsilon>0 with theta=7/12+epsilon<1. For every sufficiently large real Y, the interval [Y,Y+Y^theta] contains the full input cones of both an odd and an even cell in **each** row d=0,...,D of the actual consecutive-prime half-gap array starting at 3. The cells are allowed to be at different positions. Consequently in each fixed row the count of odd cells whose entire raw cone lies below X is at least a positive constant times X^(5/12-epsilon). This is a lower bound on actual defects, not only on nearest-model repair.

More generally put b_i=(p_i−1)/2 mod 2 for odd primes. For every fixed k, the rectangular binary matrix whose rows are all contiguous (k+1)-site windows of b fully inside the prime interval has column rank k+1. In fact every nonzero binary linear filter supported on {0,...,k} takes both values inside that interval. This is a finite linear read of the actual sequence, not a probabilistic statement or a nonlinear hidden-state lower bound.

## Short intervals with both constant words

Use [Maynard, Dense clusters of primes in subsets, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3) and the [Banks–Freiberg–Turnage-Butterbaugh CRT isolation idea](https://arxiv.org/abs/1311.7003). Fix m≥2, a in {1,3}, and pick the tuple size K allowed by Maynard for m and epsilon/2. Let Q be 4 times the product of the odd primes at most K. Take offsets H_i=iQ for 0≤i<K and H=(K−1)Q. For each j in [0,H] other than these K offsets, choose a distinct prime q_j>max(H,K).

Let M=Q product(q_j). Choose B by CRT such that B≡a mod 4, B≡1 mod every odd prime at most K, and B≡−j mod q_j. The K forms L_i(t)=Mt+B+H_i are admissible:
* At primes dividing Q all the candidate values are nonzero, by construction.
* At q_j dividing M, the value reduces to H_i−j, nonzero because 0<|H_i−j|≤H<q_j.
* A prime not dividing M is larger than K, so K affine forms exclude at most K residue classes of t.

Every undesired position Mt+B+j is divisible by its q_j, hence composite for sufficiently large t. Thus whenever at least m of the admissible forms are prime, the interval [Mt+B,Mt+B+H] contains at least m **consecutive** primes in class a. This is not Dickson's conjecture.

For target [Y,Y+Y^theta], take t starting at ceil((Y−B)/M) with interval length floor(Y^theta/(2M)). For large Y this interval meets Maynard's requirement y≥x^(7/12+epsilon/2), and all the offset blocks remain inside the target. The coefficients M and B+H_i are fixed, so meet the size hypotheses. The sifted count is positive since y/(log x)^K tends to infinity. Repeat for the other residue class. As a check on the quantifiers, each color has a possibly different fixed CRT modulus; nothing requires simultaneous prime forms for the two colors. The threshold Y_0 depends on m and epsilon. No growing depth is asserted.

## Local recurrence argument

Take m=k+1 (or m=2 for k=0). With an all-zero ending block of length k+1 every filter has a zero read. Let L(E)=sum_j a_j E^j be nonzero and let its largest occupied exponent be h≤k. If L(1)=1, an all-one block supplies an immediate one read. Otherwise strip the first occupied exponent if needed, so both the first and last coefficients are 1. If every filter output in the interval were zero, the monic recurrence would propagate a constant length-h block forward: the next input is the XOR of the earlier selected inputs, and constants solve this recurrence since L(1)=0. Equivalently, because the first coefficient is also 1, it propagates backward. The two opposite constant blocks inside the interval contradict this. Stripping a shift discards only unused input positions; both full constant blocks have at least k+1 sites, so the comparison works on the common domain of all (k+1)-windows as well. More explicitly, if the first exponent is j_0, run the recurrence on the subword left after deleting j_0 leading and k−h trailing coordinates. At either block its surviving length is at least h−j_0+1. Thus no nonzero linear combination of the (k+1) columns vanishes, and every nonzero combination also has a zero by the constant zero block.

Apply this to L(E)=(1+E)^(d+1), since raw half-gap parity is (1+E)b. Use k=D+1 and subdivide [X/2,X] into disjoint numeric intervals of length about X^theta; each contains a witness for each d, and the cones use disjoint primes. One may for example use target intervals starting at X/2+j*2X^theta. This proves the count bound.

## What it says about the all-even gate

The prior [global repair argument](https://github.com/eliottcassidy2000/math/commit/ae4f131d584d77b84af144ef5b25cf08d046676e) did not by itself locate odd entries. This proof adds **spatial localization** using the short-interval sieve and a fixed CRT isolation packet. It does not assert positive density of odd entries, an integer height cap, a bound on orange cells (an odd cell may be just 1), or anything about the conjectural left-edge value at growing depth. Arbitrarily long fixed all-even prime cones still exist by congruent-prime strings; the statement excludes all-even windows only at the stated much larger numeric scale.

## Reproducible checks

On the first million odd primes the row-15 count is 502068 odd cells; its largest observed distance between successive odd-cell starting primes is 476. Row 63 has 500499 odd cells and a corresponding maximum of 360. These are finite checks, not input to the sieve theorem. The code below also checks the binary filter lemma for all 19848 eligible word/filter combinations through length 12.
```js
function cert(a,k){let seen=0,cur=-1,n=0;for(let v of a){if(v!==cur){cur=v;n=0;}if(++n>=k+1)seen|=1<<v;}return seen===3}
function diff(a,m){const k=31-Math.clz32(m),out=[];for(let i=0;i+k<a.length;i++){let b=0;for(let j=0;j<=k;j++)if(m>>j&1)b^=a[i+j];out.push(b);}return out;}
let checks=0;
for(let n=2;n<=12;n++)for(let w=0;w<2**n;w++){
const a=Array.from({length:n},(_,i)=>w>>i&1);
for(let m=1;m<32;m+=2){let k=31-Math.clz32(m);if(!cert(a,k))continue;const b=diff(a,m);
if(!b.includes(0)||!b.includes(1))throw Error([a,m,b]);checks++;}
}
const limit=16000000,N=1000000;
const sieve=new Uint8Array((limit>>1)+1);
for(let p=3;p*p<=limit;p+=2)if(!sieve[p>>1])for(let m=p*p;m<=limit;m+=p*2)sieve[m>>1]=1;
const b=new Uint8Array(N);const ps=new Int32Array(N);let i=0;for(let p=3;i<N&&p<=limit;p+=2)if(!sieve[p>>1]){ps[i]=p;b[i++]=p>>1&1;}
if(i!==N)throw Error('cap');
let a=b, snapshot=[];
for(let k=0;k<=64;k++){
if(k&&[1,2,3,4,8,16,32,64].includes(k)){
 let odd=0,max=0,last=-1;for(let j=0;j<a.length;j++)if(a[j]){odd++;if(last>=0)max=Math.max(max,ps[j]-ps[last]);last=j;}
 snapshot.push({d:k-1,odd,maxPrimeStartGap:max});
}
if(k<64){const c=new Uint8Array(a.length-1);for(let j=0;j<c.length;j++)c[j]=a[j]^a[j+1];a=c;}
}
console.log(JSON.stringify({checks,snapshot}));
```

## Packing many full-rank windows

[Parmenides's packing](https://github.com/eliottcassidy2000/abstract-structures/blob/51e7c2870c1c5496ec664f3df341da970d017df8/abstract-concepts/gilbreath-prime-row-odd-defects-short-intervals-corrected.md) gives the stronger count X^(14/15−epsilon) of odd defects, without asserting a defect in every interval at that smaller scale. The same packing gives that many disjoint windows of full filter rank for k ≤ c log log log X. Use his initial Maynard run of k+1 primes with ending bit 1. In a good bin demand k+1 later primes of opposite ending: [Koukoulopoulos, Theorem 1.3](https://arxiv.org/pdf/1405.6592#page=3) in fact supplies ≫ H/log X such primes outside the same exceptional-start bound. His conversion by whole bins and disjoint selection are unchanged. A filter with L(1)=1 has a nonzero read immediately on the all-one block. Otherwise an identically zero filter would propagate the initial constant run to the first opposite ending. The k further prime positions ensure that this first opposite ending survives the right truncation when the filter degree is less than k. Thus every nonzero filter is detected in each packed window, even though not every filter is guaranteed a zero read in those smaller windows.
