# The admissible cap-18 core: where the consecutive-prime test first fails

The [eight-phase reflected core](https://github.com/eliottcassidy2000/math/blob/4ea6c8b5110dc92e6ac44853f75d294fb5796072/research/fermat-gilbreath-period-eight-sharp-fourteen-and-prime-wheel-eighteen.md) has a phase whose half-gaps, after translation, must start

    a, a+2, a+7, a+8, a, a+18, a, a, … .

The earlier work gives arbitrarily long packets of nonconsecutive primes, and the [affine-probe result](https://github.com/eliottcassidy2000/math/blob/d1f88f921c7e66d8379ab1fa0545471e3de187a6/research/gilbreath-cap-eighteen-affine-prime-composite-probes.md) forces compositeness at any fixed list of suitable affine probes. Here we test actual consecutive primes and isolate the difference between primality at the prescribed next point and consecutivity.

## Exact finite result

Among runs of consecutive primes beginning above 5 and entirely within 10^8, the counts matching the initial k translated half-gaps are

    k          1        2      3    4   5   6
    hits 5761451   332000  16868  699 132   0

The first five-gap witness starts at 660809 with a=1. Of the 132 five-gap witnesses, 96 give a sixth target divisible by 3. The other 36 have 3|a and start at 1 mod 3. For these cases, the actual next prime is smaller than the planned sixth target 29 times and larger seven times. **Eight planned targets are themselves prime**, but preceded by another prime. Example: the first five gaps from 13574593 leave 13574657 with a=3. The planned next prime 13574699 really is prime, but 13574689 comes first. The residue obstruction alone does not establish the failure on those eight.

Replay with an odd sieve; the prefix test at each endpoint counts each candidate start exactly once:
```js
const X=100000000,A=new Uint8Array((X>>1)+1), h=[0,2,7,8,0,18];
for(let p=3;p*p<=X;p+=2)if(!A[p>>1])
 for(let j=p*p;j<=X;j+=2*p)A[j>>1]=1;
const hits=Array(7).fill(0),near=[0,0,0,0],P=Array(7);
let n=0;
for(let p=3;p<=X;p+=2)if(!A[p>>1]){
 if(n>=6){
   const at=i=>P[(n-6+i)%7], x=at(0),a=(at(1)-x)/2;
   if(x>5&&h.slice(0,5).every((v,i)=>at(i+1)-at(i)===2*(a+v))){
     const y=at(5)+2*(a+18);
     if(y<=X) {
       if(y%3===0)near[0]++;
       else {if(p<y)near[1]++;if(p>y)near[2]++;if(!A[y>>1])near[3]++;}
     }
   }
 }
 P[n%7]=p;n++;
 for(let k=1;k<=6&&k<n;k++){
   const at=i=>P[(n-1-k+i)%7],a=(at(1)-at(0))/2;
   if(at(0)>5&&h.slice(0,k).every((v,i)=>at(i+1)-at(i)===2*(a+v)))
      hits[k]++;
 }
}
if(hits.join()!=="0,5761451,332000,16868,699,132,0"||
 near.join()!=="96,29,7,8")throw Error([hits,near]);
```

## Exactly what an additional prime-tuples hypothesis would supply

For every fixed length N, *Dickson's conjecture* would give infinitely many **consecutive** packets for this phase. In the [usual formulation of the Dickson/Hardy–Littlewood problem](https://annals.math.princeton.edu/2010/171-3/p08), all positive affine forms in one variable are required to be simultaneously prime when locally admissible. Let the desired offsets be S={2ja+C_j:0≤j<N}, with C_j=0,0,4,18,34,34,70,70,… . Fix positive a divisible by every prime ≤N. The residue set of S at each such prime is contained in {0,4,18,34,70}, which is admissible; primes >N cannot be covered by N offsets. Hence S is admissible.

For each omitted integer offset e between the first and last desired offsets choose a separate prime q_e greater than the entire span. Impose x≡−e mod q_e, using CRT to give x=x₀+Qt. No q_e divides any designated form on that progression, because its offset is different and smaller in magnitude than q_e. At every p not dividing Q, t ranges over all x residues, so the designated linear forms remain admissible. Dickson would make all designated values prime infinitely often. For sufficiently large such t, each omitted value is strictly larger than its named divisor q_e and thus composite. These would be exactly the consecutive packets wanted. The system has common slope Q and does **not** satisfy the finite-complexity hypothesis that proved the earlier nonconsecutive result.

The finite absence up to 10^8 is not a global obstruction. The conditional step also explains why finite residue tests, even strengthened by prescribed composite sites, are not in themselves a proof of absence. Neither result transfers the synthetic reflected core to the original prime-2 wall.
