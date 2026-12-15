# Exact eventual slopes of the mod-eleven sharp-width tent

Following the [mod-seven search](https://github.com/eliottcassidy2000/math/blob/3f32b9025ba66b1e198240336e0b0d9e7635b604/research/ramanujan_gilbreath_prime_seven_tent_three_scale_slopes.md), take the width-25 mod-eleven tent. Its 26 labels give eight wheel primes 3,5,7,11,13,17,19,23. The exact minimum admissible span eventually has slope
```
352     if 3 does not divide s,
216     if 3 divides s but 105 does not,
200     if 105 divides s.
```
No scale divisibility by 5 alone unlocks a lower slope, unlike at seven. The three minimum-sum sign words are uniquely 3722040, 2708826, and 611675, respectively. Their unit wheel counts at the eight primes in the listed order are (1,1,2,6,10,16,19,23), (0,1,1,4,8,17,19,23), and (0,0,0,6,8,17,19,23).

For any word, wheel failure means that no normalized translation m/s works. The word is admissible for some m exactly if every failure prime divides s; at such primes use m=0. For the chosen word, let m(s) be the least positive approved shift. The exact eventual span is 2sT+50m(s). As m(s)<=P, the product of the eight wheel primes, this formula holds for s>25(P-1); no sharp onset is claimed. The spectrum concerns wheel admissibility, not actual prime occurrence.

## Complete replay with safe dominance pruning

A partial list F of failed wheels already forbids using the word unless all primes in F divide s. If the word's shape sum exceeds that of an already constructed witness admissible in regime F, it cannot win in any superset of F. All ties are kept. The following reproduces the minimum and its uniqueness for all 256 divisor regimes, examining 4,194,304 words. In particular the initial and final plateau coordinates both belong to the wheel calculation.

```js
const d=11,ps=[3,5,7,11,13,17,19,23],inc=[];
for(let i=0;i<=d;i++)inc.push(i);
for(let i=d;i>=0;i--)inc.push(i);
const M=1<<ps.length, A=Array(M).fill(Infinity);
const W=Array.from({length:M},()=>[]);
const z=new Int16Array(2*d+3);
function fill(w){
  let c=0,j=0,min=0,sum=0,i=1; z[0]=0;
  for(const t of inc){
    if(t)c+=(w>>j++&1)?t:-t;
    z[i++]=c;sum+=c;if(c<min)min=c;
  }
  for(let i=0;i<z.length;i++)z[i]-=min;
  return sum-z.length*min;
}
function good(p){
  for(let m=0;m<p;m++){
    let t=0,v=1;
    for(let i=0;i<z.length;i++){
      t=(t+2*(z[i]+m))%p;v|=1<<t;
      if(v===(1<<p)-1)break;
    }
    if(v!==(1<<p)-1)return true;
  }
  return false;
}
for(let w=0;w<(1<<(2*d));w++){
  const T=fill(w);let F=0;
  for(let i=0;i<ps.length&&T<=A[F];i++)if(!good(ps[i]))F|=1<<i;
  if(T>A[F])continue;
  for(let m=F;m<M;m=(m+1)|F){
    if(T<A[m]){A[m]=T;W[m]=[w];}
    else if(T===A[m])W[m].push(w);
  }
}
for(let m=0;m<M;m++){
  const expected=!(m&1)?[176,3722040]:(m&7)===7?[100,611675]:[108,2708826];
  if(W[m].length!==1||A[m]!==expected[0]||W[m][0]!==expected[1])throw Error(m);
}
```