# Sharp one-error cutoffs for the next three ternary digits

In the [prime-level square-report model for the width-84 verifier](https://github.com/eliottcassidy2000/math/blob/3dffde0e21c6a5c159d606aca09ab19987c079dc/research/collatz-ternary-mark-one-error-sharp-prime-cutoff.md), retain only the initial mark e≡1 mod 3. To recover e mod 3^a against one arbitrary wrong whole prime report, the exact least maximal prime for a=9,10,11 is respectively **629857, 2480057, 8503057**. At each new cutoff, **three** fixed reports suffice. Unlike a=8, the winning banks do not need a reflection-center clash: the third lane-injective row arrives before any such clash could help. This is not a stronger inverse-length exclusion.

Here are all full-depth rows up to the respective sharp cutoffs. A dash means no center; a center participates in a lane reflection only if c≡2 mod 3.

| a | Prime | Square period | Center | Lane-reflecting? |
|---:|---:|---:|---:|:---|
|9|472393|39366|—|no|
|9|590489|295245|104094|no|
|9|629857|78732|—|no|
|10|590489|295245|104094|no|
|10|1062881|531441|282068|yes|
|10|1180979|295245|—|no|
|10|2480057|1240029|864784|no|
|11|1062881|531441|282068|yes|
|11|2480057|1240029|864784|no|
|11|5314411|885735|754012|no|
|11|8503057|708588|—|no|

The winning bank in each block consists of its three “no” rows. Distinct targets cannot be directly equal at any such row since its period contains 3^a; reflection is excluded by the lane, giving Hamming distance three.

## Lower bound and exact integer replay

A weak row has period divisible by at most 3^(a−1). Take Δ divisible by all weak periods below the proposed cutoff and by 3^(a−1), but with v_3(Δ)=a−1 (their lcm suffices). Then e and e+Δ differ in the target and agree directly at every weak prime. At a=9 there are only two strong primes before the winning cutoff, so any e≡1 mod 3 gives distance at most two. At a=10,11 there are three, but the only reflective one is 1062881. Its period 531441 is odd, so choose e solving 2e+Δ≡282068 mod 531441. The congruence forces e≡1 mod 3 and makes this one strong row agree as well. Thus even all primes below the stated cutoff leave distance at most two, which one wrong report on either side can hide.

The square period divides (p−(6/p))/2 for p≥7; hence every full-depth prime is congruent to ±1 modulo 2·3^a. The usual p=5 exception has period two and cannot supply these digits. The following exact finite replay enumerates all eligible rows. Products in the recurrence are exact JavaScript integers at these bounds.
```js
function isPrime(p){
 if(p%2===0)return p===2;
 for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;
 return p>2;
}
for(const [a,X] of [[9,629857],[10,2480057],[11,8503057]]){
 const N=3**a, out=[];
 for(let k=1;2*N*k-1<=X;k++)for(const s of [-1,1]){
   const p=2*N*k+s;if(p>X||!isPrime(p))continue;
   let x=7,y=2,L=0,c=null;
   do{
     if(x===7&&y===p-2)c=L;
     [x,y]=[(49*x+120*y)%p,(20*x+49*y)%p];L++;
   }while(x!==7||y!==2);
   if(L%N===0)out.push([p,L,c]);
 }
 console.log(a,out);
}
```

The general sufficient center-clash test does persist: two full-depth reflective rows with different centers modulo 3^a cannot both hide the same pair in the lane. What changes at these three cutoffs is which exact mechanism supplies the third separating report first. No external trusted high-precision ternary mark or prime-power repeat is assumed.
