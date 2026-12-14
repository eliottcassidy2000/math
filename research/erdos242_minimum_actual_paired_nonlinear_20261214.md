# Least actual (1,3) pairs in the two nonlinear companion shapes

Drop the extraneous prime-parent assumption from the [earlier minimum result](https://github.com/eliottcassidy2000/math/blob/8afe56424325b26ca21d0e8461f8e3becb0200c7/research/erdos242_least_nonlinear_witnesses_with_prime_parent_erdos_20261214.md), and use the actual parent count. On the hard 131→263 simultaneous minus phase, with exact frozen companion part 786 and full row counts (1,3), the least prime inputs in the two nonlinear shapes are:

| Shape | Companion cofactor U | Least input P | Stripped parent cofactor (P+131)/12 |
|---|---|---:|---|
| (3,2) | 31³·38119² | 136097647040159281 | 41422247·273801433 |
| (5) | 2530111⁵ | 325972085708979575845924666063996081 | 13·59·35416350033570140791604157547153 |

Both parent cofactors are composite and invisible in the sense of counting. The smaller known unpaired witnesses at square-base 21319 and fifth-power base 541831 actually have parent count two, not one.

The [full companion phase classification](https://github.com/eliottcassidy2000/math/commit/adfac4dd6b1041493ab3609147ffa95d5e4f51eb) gives the necessary signed box test. Unlike the prime-parent scan, do not insist that U≡1 mod3, and do not discard 11 as a possible prime factor. Enumerate U≡26 mod35, U≡22 mod263 with prime bases coprime to the frozen 786 and the row modulus. These conditions cover all bounded candidates; the replay further checks the hard input phase at each surviving prime. For (3,2) the first factor is bounded by q³·11²≤U_max; its log fixes the second log. For (5) the unique base residue is 7941 mod9205. There are six and thirty candidates, respectively, up to these endpoints. Base-2 Fermat witnesses exclude all except two primes in each list. Recursive full n−1 certificates establish primality of the remaining inputs and each of their parent factors, then the exact divisor scan distinguishes counts 2 and 1. The companion counts are exactly three by construction. This is a bounded proof of minimality, not a nonlinear infinitude conjecture.

```js
const certificates={"8681483":[["2","1483","2927"],{"2":"2","1483":"2","2927":"2"}],"11408393":[["2","2","2","991","1439"],{"2":"3","991":"2","1439":"2"}],"20711123":[["2","43","73","3299"],{"2":"2","43":"2","73":"2","3299":"2"}],"41422247":[["2","20711123"],{"2":"5","20711123":"2"}],"95182757":[["2","2","29","820541"],{"2":"2","29":"2","820541":"2"}],"273801433":[["2","2","2","3","11408393"],{"2":"5","3":"5","11408393":"2"}],"325589021":[["2","2","5","79","206069"],{"2":"2","5":"3","79":"2","206069":"2"}],"445768553":[["2","2","2","139","400871"],{"2":"3","139":"2","400871":"2"}],"769352443":[["2","3","17","661","11411"],{"2":"2","3":"3","17":"2","661":"2","11411":"2"}],"1011212929":[["2","2","2","2","2","2","2","3","3","11","199","401"],{"2":"7","3":"5","11":"2","199":"2","401":"2"}],"42569767482565681":[["2","2","2","2","3","3","3","5","7","7","609517","659881"],{"2":"11","3":"2","5":"2","7":"2","609517":"2","659881":"2"}],"136097647040159281":[["2","2","2","2","3","3","5","7","35099","769352443"],{"2":"29","3":"3","5":"2","7":"2","35099":"2","769352443":"2"}],"12469754101798303":[["2","3","17","375481","325589021"],{"2":"3","3":"2","17":"2","375481":"2","325589021":"2"}],"3117438525449575751":[["2","5","5","5","12469754101798303"],{"2":"7","5":"2","12469754101798303":"2"}],"146825599153870334510261754666481":[["2","2","2","2","3","3","5","7","31","8689","34693","3117438525449575751"],{"2":"11","3":"3","5":"2","7":"2","31":"2","8689":"2","34693":"2","3117438525449575751":"2"}],"1397988546869563703":[["2","97","571","132589","95182757"],{"2":"5","97":"2","571":"2","132589":"2","95182757":"2"}],"8149009446603186302902489":[["2","2","2","3","7","13","17","157","1397988546869563703"],{"2":"19","3":"2","7":"2","13":"2","17":"2","157":"2","1397988546869563703":"2"}],"325972085708979575845924666063996081":[["2","2","2","2","3","3","5","7","223","35591","8149009446603186302902489"],{"2":"11","3":"2","5":"2","7":"2","223":"2","35591":"2","8149009446603186302902489":"2"}],"9890019107":[["2","11","2281","197083"],{"2":"2","11":"2","2281":"2","197083":"2"}],"608957017349":[["2","2","47","613","1069","4943"],{"2":"2","47":"2","613":"2","1069":"2","4943":"2"}],"126598269053":[["2","2","71","445768553"],{"2":"2","71":"2","445768553":"2"}],"253196538107":[["2","126598269053"],{"2":"2","126598269053":"2"}],"1255867488837625351":[["2","3","5","5","43","769","253196538107"],{"2":"3","3":"3","5":"2","43":"2","769":"2","253196538107":"2"}],"35416350033570140791604157547153":[["2","2","2","2","3","7","83","1011212929","1255867488837625351"],{"2":"5","3":"3","7":"2","83":"2","1011212929":"2","1255867488837625351":"2"}]}, parents={"42569767482565681":["3","409","877","9890019107"],"136097647040159281":["3","41422247","273801433"],"146825599153870334510261754666481":["3","1301","4523","393311","8681483","608957017349"],"325972085708979575845924666063996081":["3","13","59","35416350033570140791604157547153"]};
const pow=(a,e,n)=>{let x=1n;for(a%=n;e;e>>=1n,a=a*a%n)if(e&1n)x=x*a%n;return x};
const gcd=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a};
function trial(n){if(n<2n)return false;if(n%2n===0n)return n===2n;for(let d=3n;d*d<=n;d+=2n)if(n%d===0n)return false;return true}
const known=new Set;
function prove(n){if(known.has(n))return;if(n<1000000n){if(!trial(n))throw Error('trial');known.add(n);return}
 const [F,W]=certificates[n],f=F.map(BigInt);
 if(f.reduce((a,b)=>a*b,1n)!==n-1n)throw Error('n-1');
 for(let q of new Set(f)){prove(q);let a=BigInt(W[q]);if(pow(a,n-1n,n)!==1n||gcd(pow(a,(n-1n)/q,n)-1n,n)!==1n)throw Error('certificate')}
 known.add(n);
}
const S=new Set([0,1,2,46,47,48,49,50,81,82,83,84,85,129,130]),l=[];
for(let i=0,a=1;i<131;i++,a=a*2%263)l[a]=l[263-a]=i;
function invisible(e,x){
 function go(i,v,z,u,d){if(i===e.length)return !S.has((v%131+131)%131)||z||u||d;
  for(let y=-e[i];y<=e[i];y++)if(!go(i+1,v+y*x[i],z&&y===0,u&&y===e[i],d&&y===-e[i]))return false;
  return true;
 }return go(0,0,true,true,true)
}
const ok=U=>U%35n===26n&&U%263n===22n;
const allowed=q=>![3n,131n,263n].includes(q)&&trial(q);
const A=[],B=[],cap=31n**3n*38119n**2n;
for(let q=11n;q**3n*121n<=cap;q+=2n){
 if(!allowed(q))continue;const v=l[Number(q%263n)],w=((46-3*v+393)*66)%131,q3=q**3n;
 if(!invisible([3,2],[v,w]))continue;
 for(let r=1n;r<9205n;r++)if(l[Number(r%263n)]===w&&ok(q3*r**2n))
  for(let s=r;q3*s**2n<=cap;s+=9205n)if(s!==q&&allowed(s))A.push(q3*s**2n);
}
const q5=[];
for(let q=1n;q<9205n;q++)if(ok(q**5n)&&invisible([5],[l[Number(q%263n)]]))q5.push(q);
if(q5.join()!=='7941')throw Error('phases');
for(let q=q5[0];q<=2530111n;q+=9205n)if(allowed(q))B.push(q**5n);
for(const a of [A,B]){
 const seen=[];
 for(const U of a.sort((x,y)=>x<y?-1:1)){
  const p=3144n*U-263n;if(pow(2n,p-1n,p)!==1n)continue;
  if(p%840n!==1n||p%131n!==130n||p%263n!==262n)throw Error('phase');
  prove(p);const f=parents[p].map(BigInt),X=(p+131n)/4n,N=p*X;
  f.forEach(prove);if(f.reduce((x,y)=>x*y,1n)!==X||new Set(f).size!==f.length)throw Error('parent factors');
  let D=[1n];for(const q of [p,...f])D=D.flatMap(x=>[x,x*q,x*q*q]);
  seen.push([p.toString(),D.filter(x=>x<N&&(x+N)%131n===0n).length]);
 }
 if(seen.map(x=>x[1]).join()!=='2,1')throw Error('minimum');
 console.log(a.length,seen)
}

```
