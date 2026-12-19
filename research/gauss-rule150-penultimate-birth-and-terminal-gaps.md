# Rule 150's terminal birth gap depends sharply on the width

The [sharp final birth rows](https://github.com/eliottcassidy2000/math/blob/99c14b33379c6342c0f2dfd5415157099d3d5ef2/research/hadamard-rule150-sharp-all-width-horizontal-word-cutoff.md) and the [closed last-born cohort](https://github.com/eliottcassidy2000/math/blob/33efeb87d85ce57daf7bd97af1227a54c4f8991d/research/rule150-number-of-last-born-spatial-words.md) do not determine how long the final release has been silent. Here is the previous row with a nonempty cohort, and both cohort sizes. Let M≥8 be dyadic and 1≤j≤M.

| Width M+j | Previous birth row | New words there | Final birth row | New words there |
|---|---:|---:|---:|---:|
| j=1 | 3M/2−2 | M−5 | 3M/2−1 | M−1 |
| j=2 | 3M/2−1 | M | 2M−1 | 3 |
| j=3 | 5M/2−1 | 1 | 3M−1 | 2 |
| j=4 | 5M/2−1 | 2 | 3M−1 | 4 |
| 5≤j≤M | 3M−2 | 2(j−4) | 3M−1 | 2(j−2) |

Thus at widths M+2, M+3 and M+4 there are exactly **M/2−1 silent rows** before the final cohort, while at either side of that three-width band the previous row is active. At M=4 the same table applies for its four widths except that the j=1 previous cohort has size one. For widths 1,2,3,4 the last cohort sizes are 2,1,1,3.

## Derivation

Use the [cumulative birth difference](https://github.com/eliottcassidy2000/abstract-structures/blob/79ec2e23e799ee764ed03266bd29fbb48f781465/abstract-concepts/rule150-singleton-cumulative-word-birth-counts.md). At an even time 2s>0 the two even parents alone contribute, at widths floor(n/2),ceil(n/2), evaluated at s. At odd time 2s+1 the two odd parents at those widths plus one contribute, minus the period-three duplicates whose later parent is born exactly at s. Write m=M/2.

* **j=1:** At the even row 3M/2−2 the parent time is 3m/2−1 and the widths are m,m+1. Their cohorts contribute m−4 and m−1, respectively. For m=4 the first contribution is zero, consistent with m−4.
* **j=2:** The even charts have width m+1, and their last possible contribution is at row 3m−2. The odd charts both have width m+2. By induction the previous nonempty cohort there is at s=3m/2−1, with m arrivals; the next is at s=2m−1. Period-three duplicates are charged only at the latter time. The corresponding previous odd row is 3m−1, with 2m=M words. This simultaneously proves the auxiliary identity E(M+2,3M/2−1)=M. The direct base is width six (four arrivals at row five and three at row seven).
* **j=3,4:** The even parents have width at most m+2 and stop by row 4m−2; the proposed previous row 5m−1 is later. For j=3 the odd parents have widths m+2 and m+3; width m+2 is already exhausted by s=2m−1, and width m+3 has one arrival at its previous cohort s=5m/2−1, by induction. For j=4 both odd parents have width m+3 and contribute one each. No period-three duplicate can arrive this late, because both parents' period-three clocks are at most 2m−1. Base widths seven and eight have respective previous cohorts of one and two at row nine.
* **j≥5:** At the even row 3M−2, the parent time is 3m−1. The two parent offsets above m are floor(j/2),ceil(j/2). A parent of offset two is already exhausted; all others have final cohort 2(offset−2), so the sum is 2(j−4). This is positive and the row immediately precedes the final birth.

In particular a long quiet stretch is not enough to certify the whole Rule 150 local comparison, even though the final cohort can be as small as two. This is a moving pattern result on a public additive impulse, not a Rule 30 stationary-center theorem. It connects the [Rule 150 edge of the three-copy seam](https://github.com/eliottcassidy2000/abstract-structures/blob/99e61a09d5d5699d335de8975554609699f83338/abstract-concepts/rule150-three-copy-seam-exact-word-counts.md), the [Rule 218 near-maximal deadline bands](https://github.com/eliottcassidy2000/math/blob/2879cdda443c1b6db0eafac333d5bc0c4dc250bf/research/cauchy-rule218-near-maximal-delay-period-eight.md), and [Gilbreath's distinct early and true-return deadlines](https://github.com/eliottcassidy2000/math/blob/8e234d047217987c3c9daccef867d2063c750f67/research/gauss-gilbreath-cut204-three-suffix-routes.md): the terminal time alone forgets the preceding activity.

## Node replay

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

let checks=0;
for(let M=4;M<=512;M*=2)for(let j=1;j<=M;j++){
 const n=M+j,H=j===1?3*M/2-1:j===2?2*M-1:3*M-1;
 const [P,C]=j===1?[3*M/2-2,M===4?1:M-5]:j===2?[3*M/2-1,M]:j<=4?[5*M/2-1,j-2]:[3*M-2,2*(j-4)];
 if(E(n,P)!==C||G(n,H-1)!==G(n,P))throw Error([M,j,H,P,C]);
 checks++;
}
console.log(checks);
~~~
