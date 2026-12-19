# The exact last-born Rule 150 cohort at every word width

[Hadamard's sharp first-birth deadline](https://github.com/eliottcassidy2000/math/blob/99c14b33379c6342c0f2dfd5415157099d3d5ef2/research/hadamard-rule150-sharp-all-width-horizontal-word-cutoff.md) determines the final row H(n) exposing any new width-n word in the Rule 150 singleton. The number of new words on that row, C(n), also has a closed form. For dyadic M≥4 and 1≤j≤M:

| Width n=M+j | Last birth row H(n) | Number C(n) first born there |
|---|---:|---:|
| j=1 | 3M/2−1 | M−1 |
| j=2 | 2M−1 | 3 |
| 3≤j≤M | 3M−1 | 2(j−2) |

For example, width 1026 has only three new words on its final row, between a cohort of 1023 at width 1025 and a cohort of two at width 1027. The paradox is only apparent: the three widths have **different** terminal times. Width 2048 has 2044 final arrivals. These are numbers of distinct local patterns, not numbers of occurrences.

## Derivation by subtracting successive birth censuses

Let E(n,t)=G(n,t)−G(n,t−1), with G the known cumulative inventory. For an odd t=2s+1 the even-chart counts do not change, so the [cumulative recurrence](https://github.com/eliottcassidy2000/abstract-structures/blob/79ec2e23e799ee764ed03266bd29fbb48f781465/abstract-concepts/rule150-singleton-cumulative-word-birth-counts.md) says:

    E(n,2s+1) = E(floor(n/2)+1,s) + E(ceil(n/2)+1,s) − J(n,s),

where J counts precisely those period-three words whose *later* parent birth is s. The five fixed duplicate incidences disappear in the subtraction. The three period-three parent clocks at widths m+1 have two times m−1 and one time 3m/2−1; at widths m+2 through 2m all three are 2m−1.

An auxiliary cohort is E(M+2,3M/2−1)=M. With m=M/2, the two parents have width m+2 and are read at s=3m/2−1, strictly before their period-three births. Thus this cohort doubles when M doubles. At M=4 the width-six row 5 has four new words.

For j=1, the parents have widths m+1,m+2 at s=3m/2−1. The first contributes its terminal cohort m−1, and the second its auxiliary cohort m. There is no overlap jump: the wider parent's three clocks are still in the future. Thus C(M+1)=2m−1. For j=2, both parents have width m+2 at their terminal row 2m−1. All three overlap clocks arrive simultaneously; subtracting them from 3+3 leaves 3.

For j≥3 the parent time is s=3m−1. Put i=floor(j/2)+1 and i'=ceil(j/2)+1 for the parent width offsets above m. At j=3 one parent is past its deadline and the other contributes two. For 4≤j≤M−2 both parent offsets lie in [3,m], so their counts add to 2(i−2)+2(i'−2)=2(j−2), with no overlap jump. At j=M−1 or M, one or both parents have width 2m+1. Each such parent contributes 2m−1 at this same time, while the remaining width-2m parent, if any, contributes 2m−4. The width-2m+1 parent contributes one late period-three phase; in the two charts these late phases correspond to different output words. Subtract exactly one at j=M−1, or two at j=M, again giving 2(j−2). Direct enumeration at M=4 starts the induction.

For an n-bit local rule, among truth tables that agree up until just before the final release, a fraction 1−2^(−C(n)) first disagree on the update immediately after that row. In particular the width-M+2 fraction is always 7/8. This statement is about comparing public local rules on a fixed impulse, not about the Rule 30 stationary center.

Archive connections: [Shannon's per-word parent decoder](https://github.com/eliottcassidy2000/math/blob/941db85f0b008ee334a4fabaad3629a3303e000a/research/rule150-singleton-first-birth-of-any-spatial-word.md) keeps a birth time rather than just membership; [Weil's phase-preserving three-copy seam](https://github.com/eliottcassidy2000/abstract-structures/blob/99e61a09d5d5699d335de8975554609699f83338/abstract-concepts/rule150-three-copy-seam-exact-word-counts.md) singles out the period-three words; [the Gilbreath cut-204 compatibility branches](https://github.com/eliottcassidy2000/math/blob/8e234d047217987c3c9daccef867d2063c750f67/research/gauss-gilbreath-cut204-three-suffix-routes.md) similarly require keeping distinct arrival clocks before taking a union.

## Exact recurrence replay

~~~js

const base=Array.from({length:6},()=>[]);let x=1n;
for(let t=0;t<=5;t++){
 for(let n=1;n<=5;n++){const set=new Set(t?base[n].at(-1):[]),m=(1n<<BigInt(n))-1n;let z=x<<BigInt(n);while(z){set.add(z&m);z>>=1n;} set.add(0n);base[n].push(set);}
 x^=(x<<1n)^(x<<2n);
}
const mod=x=>(x+6)%3,pm=new Map(),gm=new Map();
function phase(n,p){if(n===3)return [1,1,2][p];const k=n+":"+p;if(pm.has(k))return pm.get(k);
 const m=n>>1,a=n-m,z=1+2*Math.min(phase(m+1,mod(-p)),phase(a+1,mod(1-p)));pm.set(k,z);return z;}
function G(n,t){
 if(t<0)return 0;if(t===0)return n+1;if(n<=5)return base[n][Math.min(t,5)].size;
 const k=n+":"+t;if(gm.has(k))return gm.get(k);
 const m=n>>1,a=n-m,b=m+1,c=a+1,u=t>>1,v=(t-1)>>1;
 let j=0;for(let p=0;p<3;p++)if(v>=Math.max(phase(b,mod(-p)),phase(c,mod(1-p))))j++;
 const z=G(m,u)+G(a,u)+G(b,v)+G(c,v)-5-j;gm.set(k,z);return z;
}
const E=(n,t)=>G(n,t)-G(n,t-1);

let cases=0;
for(let M=4;M<=1024;M*=2){
 if(E(M+2,3*M/2-1)!==M)throw Error("aux:"+M);
 for(let j=1;j<=M;j++){
  const t=j===1?3*M/2-1:j===2?2*M-1:3*M-1;
  const w=j===1?M-1:j===2?3:2*(j-2);
  if(E(M+j,t)!==w)throw Error([M,j,t,w]);
  cases++;
 }
}
console.log(cases);
~~~
