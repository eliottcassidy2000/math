# Both late length-83 square vetoes can prune at prefix 80

Keep the two marked landing-4, 54-odd tapes in the [fixed (32,32) pair's through-83 certificate](https://github.com/eliottcassidy2000/math/blob/8b5e43dd0ca7ce2b49c961506814727a0d66f2ff/research/heraclitus_collatz_third_square_join_exclusion_83_whole_initial_ascent.md). The [short carry compiler](https://github.com/eliottcassidy2000/math/blob/21fce16f09235e49cf9843fd1248a50dae4cd3a2/research/collatz-83-late-veto-truncated-ternary-carry-compiler.md) shows four and eight ternary digits suffice for the terminal prime tests. They can be read from prefixes of **46 and 53** inverse steps. The prime test, allowing *every* suffix with the required remaining odd count, then first prunes these two tapes at depth **80**, not 83.

| Prime | Ternary exponent gate fixed by prefix | First prefix where all suffixes fail | Suffix still passing this relaxed test at prefix 79 |
|---:|---:|---:|---|
| 82,241 | 46 (27 odd moves) | 80 | 0001 gives a square among 63759 and 11587 |
| 139,969 | 53 (31 odd moves) | 80 | 1011 gives a square among 16688 and 114878 |

The prefix-79 witnesses need not be legal on the full linked integer problem. Sharpness here is for the suffix test with only the final length and odd count fixed and the indicated prime and exponent phases retained. This is not an earlier cutoff for all the other tapes in the certificate.

## Phase freeze and the suffix test

Use the original affine carry c, with c=-14 after the first E and updates c↦2c, or c↦2c−3^h for an O at current odd count h. Once the count reaches 23+j, every future subtracted term is zero modulo 3^(23+j). Consequently final c modulo that power is known: multiply the present carry by 2^(83−prefix length). This is also true of co=c−7·3^54 at these precisions. Substituting into the [linked conversion to the mark Y²](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md) gives Y²≡22 mod 81 on the first prefix and Y²≡3307 mod 6561 on the second. Retain the original congruences modulo 14755320498 and 131072 on the **same** exponent. The phase lists at the late primes now equal the full lists of the original certificate, without reading any more ternary digits.

For the suffix check carry c modulo the late prime, keep the target odd count, and ask whether any ending gives a square at any retained exponent. At depth 80 the first word has already used all 54 odd moves, so the unique remaining coefficient class is EEE. The second needs all three final odds, hence OOO. Those give exactly the nonsquare rows of the original certificate. At depth 79 the displayed suffixes survive, proving no earlier prefix can be pruned by this relaxation alone. In a larger scanner the same check can use a table of reachable suffix carries keyed by remaining steps and odd count; the last-literal forced cases need no table.

The archive analogues are [shared-address intersection](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/landing-cylinder-overlap-and-joint-square-conic.md), [Ferrers CRT cuts](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3ae21655ad12a79287af77a18982f6cda1638f56/sources/project11-raw-ferrers-residue-crt-splitting.md), and [finite terminal banks](https://github.com/eliottcassidy2000/math/blob/6271807d3d2e9fbbfb790dfc1860b7eee7a4cb76/research/gilbreath-seven-hulls-499-wheel-optimal-terminal-offset-bank.md). Pinning the phase early is not the same as resolving the endpoint early.

## Exact suffix replay

The two input rows retain exactly the original tape, coefficients, and prime phases. Replacing the exponent-phase lists by their short-carry constructions gives the same data.

```js
const mod=(n,m)=>(n%m+m)%m;
function model(row,p,ph,L){
 p=BigInt(p);const w=row.t[4],h=54,N=83;const pow3=[1n];for(let i=1;i<=h;i++)pow3.push(pow3.at(-1)*3n%p);
 const H=pow3[h],A=BigInt(row.A),F=BigInt(row.F),K=92064214136n,P=14755320499n,ca=BigInt(row.t[6]),D=16n;
 const ysq=[],max=Math.max(...ph);let a=1n,b=1n;for(let i=0;i<=max;i++){if(ph.includes(i))ysq.push(b*b%p);[a,b]=[mod(5n*a+12n*b,p),mod(2n*a+5n*b,p)];}
 let c=-14n,k=0;for(const x of w.slice(1,L)){c=mod(2n*c,p);if(x==="1"){c=mod(c-pow3[k],p);k++;}}
 const Sq=new Uint8Array(Number(p));for(let a=0n;a<p;a++)Sq[Number(a*a%p)]=1;
 function go(t,b,c,s){if(b>h||b+N-t<h)return null;
 if(t===N){const co=c-7n*H,B=ca*K+D*co*P;
 const z=ysq.map(v=>Number(mod(F*(A*v+B),p)));return z.some(x=>Sq[x])?[s,z]:null;}
 return go(t+1,b,mod(2n*c,p),s+"0")??go(t+1,b+1,mod(2n*c-pow3[b],p),s+"1");}
 return go(L,k,c,"");
}

const D=[{"t":[4,83,54,"-1013430850948736385620396616","00111000111111100001101101101101101011110001011100111011011111111111111011001111000",7,"1831170876118841513377068579"],"F":"13728288102598653089084762463260389296","A":"51079184371333440088275164418915489432","B":"-166768661208745275374069499403009994472","x":"170884336048798"},{"t":[4,83,54,"-329661329354970509162689425","00111010111111000000100011010110111010111101011101011111111111110101101101011010111",7,"1831170876118841513377068579"],"F":"13728288102598653089084762463260389296","A":"51079184371333440088275164418915489432","B":"-5340846191722606774019764652577861528","x":"182546676450940"}];
const tests=[[82241,[13402,15103,54523,56224],"0001",[63759,11587,63759,11587]],[139969,[46741,136408],"1011",[16688,114878]]];
for(const [i,[p,E,w,z]] of tests.entries()){
 const r=model(D[i],p,E,79);
 if(JSON.stringify(r)!==JSON.stringify([w,z])||model(D[i],p,E,80)!==null)throw Error("suffix");
}
```
