# Two centered quadratic wheels have exact extremal runs six and twenty

Extend the [extremal wheel and Schinzel transfer](https://github.com/eliottcassidy2000/math/blob/e747b24804d939af040fa742d8a12cf44d8ecb82/research/gilbreath-quadratic-repair-wheel-extremal-run-schinzel.md) to the centered polynomial F(x)=x²+x+1, with even offsets so 2 never fires. The stable longest repairable run is **6 for {0,2}** and **20 for {0,2,4}**. The six-endpoint maximum is also attained by actual primes (not necessarily consecutive). The twenty-endpoint maximum is attained by an admissible polynomial tuple; simultaneous prime values follow conditionally from Schinzel H.

## Upper bounds on tiny wheels

For {0,2} take p=3,7; an endpoint x is good iff some allowed offset avoids both primes. The maximum cyclic run mod 21 is 6, at starting residues 3 and 12. For {0,2,4}, use p=3,5,7; the maximum mod 105 is 20, at starting residues 10 and 75. All other starts have an earlier obstruction. In both cases the two starts form one orbit under reversal: F(−x−1)=F(x), so the reflected start of a length-L run is −start−L.

## Lower witnesses

At x=3,...,8 select offsets (0,2,0,0,2,0). This produces 13,23,31,43,59,73, all prime and greater than the upper wheel's primes. The chosen word also passes all primes in the modular sense: that same start works up to 12, and no prime above 12 can cover all residues via the six degree-two polynomials.

The twenty-word is
```
0 4 4 0 2 0 4 2 0 0 2 4 4 4 0 0 4 0 4 2
```
At primes (3,5,7,11,13,17,19,23,31,37), valid start residues are respectively (0,0,5,4,10,3,0,2,1,0). Prime 29 has no roots for any of the three offsets and prime 2 cannot divide their values. All larger primes have at most forty forbidden residues in total, hence cannot cover the start classes. CRT proves survival for every finite wheel. The word gives distinct irreducible polynomials F(x+j)+c_j: their discriminants are −3,−11,−19 and their linear coefficients are distinct. Its admissibility is exactly the local hypothesis needed for the simultaneous prime-value prediction of Schinzel H.

## Short exact replay

```js
const F=(x,c)=>x*x+x+1+c;
function upper(M,primes,C){
  let longest=0, witnesses=[];
  for(let s=0;s<M;s++){
    let k=0;
    while(k<=M && C.some(c=>primes.every(p=>F(s+k,c)%p!==0))) k++;
    if(k>longest){longest=k;witnesses=[];}
    if(k===longest)witnesses.push(s);
  }
  return [longest,witnesses];
}
if(JSON.stringify(upper(21,[3,7],[0,2]))!=="[6,[3,12]]") throw Error(21);
if(JSON.stringify(upper(105,[3,5,7],[0,2,4]))!=="[20,[10,75]]") throw Error(105);
const word=[0,4,4,0,2,0,4,2,0,0,2,4,4,4,0,0,4,0,4,2];
const primes=[2,3,5,7,11,13,17,19,23,29,31,37];
const starts=[0,0,0,5,4,10,3,0,2,0,1,0];
if(!primes.every((p,i)=>word.every((c,j)=>F(starts[i]+j,c)%p!==0))) throw Error("witness");
```

These are endpoints selected from quadratic values, not a model forced on a Gilbreath wall failure. Even Schinzel H alone here does not assert consecutive primes, since it controls only the named endpoints and not intervening values.
