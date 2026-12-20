# Base three first has a nonzero-sum odd tie at length 17

The [universal shear construction](https://github.com/eliottcassidy2000/math/blob/2f03402823823f530dee88572774a69f4c319642/research/pascal-odd-tie-universal-construction-and-sum-lattice.md) gives length 53 for sum −8 in base 3. The exact shortest positive or negative length is **17**, with **136 ordered words** including both signs, or **two classes up to rotation, reflection and global sign**. All shortest words have five zeros, ten digits +1 and two digits −1 up to global sign. Two representatives are

    (0,1,−1,1,0,1,1,1,0,1,0,1,1,−1,1,0,1)
    (0,1,−1,1,1,0,1,0,1,1,−1,1,0,1,1,0,1).

This is the shortest-period counterpart in base three to [Euler's base-seventeen result](https://github.com/eliottcassidy2000/math/blob/d3c5a85c583cc5bf1ae9d2afc75fae879c624118). It also separates two mirror pairs at fixed digit counts, an instance of the [marked versus converse distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md).

## A short exact certificate

Take the positive sign by global negation. The [all-period congruence](https://github.com/eliottcassidy2000/math/blob/cf3e56cd851fde29b88b48b14e34190bbdaf3c4d/research/euler-pascal-all-odd-tied-sums-mod-24.md) forces sum at least 8. At least one digit is negative: with all digits nonnegative and at least one positive, the singleton term of the cyclic matching expansion makes the trace positive. At least two original zeros are necessary. If there were exactly one, its contraction would merge two nonzero digits, and the shorter trace forces a zero modulo 3. All merged values lie in [−2,2], so the neighbors must cancel, making a true zero. Contracting that new zero joins two original digits, each nonzero, and the same trace-mod-three argument forces cancellation again. Iterating removes all zeros except a single forced merged zero, with all remaining nonzero slots still original. At the one-letter end it forces zero sum. The zero-free initial case is already excluded mod three. This is the base-three use of the [single-middle peeling law](https://github.com/eliottcassidy2000/math/blob/0ed49b0d95af1bc08f83c03be61401c5b69f44e1/research/euler-pascal-odd-period-single-middle-ties.md).

Thus length ≤11 cannot work: with a negative and two zeros the maximum sum is n−4. Rotate one zero to the front. For a partial product A=[[a,b],[c,d]], adding the last digit x makes the trace 2ax+b+3c, so either x is forced or the coefficient vanishes and we try the whole alphabet. At a prefix with m slots left and sum s, the maximal possible final sum is s+m−(2 if no negative yet)−(1 if only the initial zero yet). Discard only when this is <8. These exact tests leave respectively 683, 16,641, 257,799 last-digit checks at lengths 13,15,17. The first two lengths produce none. At 17 there are 20 positive words with first digit zero. They form four distinct rotation classes, paired by reflection (neither pair is self-reflecting). Conversion to ordered words gives 4·17·2=136, because 17 is prime and no word is constant. Checking the four canonical rotation keys under reversal gives the two stated representatives.

For the arithmetic safety of the replay, entrywise absolute values are bounded above by the product of K(2) matrices; K(2)(3,1)^T=3(3,1)^T bounds every intermediate by 3^(n+1), well within exact integer arithmetic in the base-three checks. The optional final division is validated by exact integer divisibility.

```js
function scan(q,n,stop=false){const h=(q-1)/2,mod=q%3===2?24:8,v=[0],hits=[],nec=new Map();let checked=0;
function go(a,b,c,d,s,negative,zeros){
 const m=n-v.length;if(s+m*h-(negative?0:h+1)-(zeros>=2?0:h)<mod)return false;
 if(m===1){checked++;let x=-(b+q*c)/(2*a);if(a===0){if(b+q*c!==0)return false;}else if((b+q*c)%(2*a)!==0||Math.abs(x)>hreturn false;
 for(const t of (a===0?Array.from({length:q},(_,i)=>i-h):[x]))if(s+t>=mod&&(s+t)%mod===0&&(negative||t<0)&&(zeros>=2||t===0)){const w=[...v,t];hits.push(w);const key=w.map((_,i)=>w.slice(i).concat(w.slice(0,i)).join(',')).sort()[0];nec.set(key,w);if(stop)return true;}
 return false;}
 for(let x=h;x>=-h;x--){v.push(x);if(go(a*2*x+b,a*q,c*2*x+d,c*q,s+x,negative||x<0,zeros+(x===0)))return true;v.pop();}return false;
}
go(0,q,1,0,0,false,1);return {checked,count:hits.length,necklaces:[...nec.values()]};}
for(let n of [13,15,17]) console.log(n,scan(3,n));
```

The two mirror-paired classes have identical length and signed sum, but they are different marks in the carry word. They do not assert any occurrence in prime gaps.
