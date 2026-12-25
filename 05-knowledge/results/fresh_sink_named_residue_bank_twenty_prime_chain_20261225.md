# Named fresh-sink residue bank and a twenty-prime Hamilton growth chain

Extend [Hardy's sixteen-prime fresh-sink chain](https://github.com/eliottcassidy2000/each-problem/commit/8e07f0d95a3aad477cb4236dcd05b5a04a5949b8) by four consecutive orders using a single named read bank rather than evaluating every trial board. This regenerates a new physical vertex at each step; it does not prove there will always be a prime successor.

For parent T with vertex set V, append a sink v and flip only a→v to v→a. Denote by B_a(S) the Hamilton paths on S starting at a, by E_a(V) those ending at a, and H(S) the unrooted Hamilton count (empty path convention irrelevant below). The complete next-height bank is
  H_a(new)=H(V)+B_a(V)−E_a(V)+Σ_(a∈S⊊V) B_a(S)H(V\S).
This formula is **exactly integral and valid modulo any bank of primes**. Proof: new Hamilton paths with v last count H−E_a, since the sole disallowed last predecessor is a. With v first they count B_a(V). With v internal the suffix must start at a (the only outgoing edge), and the nonempty prefix is an arbitrary Hamilton path of the complement of the suffix. Its last vertex is not a and hence beats v. These cases are disjoint. The B_a−E_a seam is mandatory; treating both endpoints as the same quantity would even give false parity on some boards.

In the squarefree named ring of the [marked transfer resolvent](https://github.com/eliottcassidy2000/math/commit/360b7d3c080b10cc18e7c6e68918255e94cdde5b), if B_a is the starting series, E_a the ending series, H_+ the nonempty unrooted series, the successor deck on each support is B_a−E_a+B_a H_+ plus the old count. Thus a single complete marked starting-subset deck and the ending vector suffice for every named one-flip port. Computing B via subset recurrence and then accumulating all complement products takes O(n²2^n) arithmetic operations and O(n2^n) memory, as against n separate enlarged-board DPs. Work in Z/Q for a finite squarefree prime bank Q, then lift only the surviving named candidates for exact primality certification. There is no claim a smaller unmarked score/profile determines these residue reads.

## Extended physical chain
Keep every old arc of Hardy's chain. At added labels 18,19,20,21 flip the arc to old label
  15,14,0,14
respectively. The new H counts at orders 19,20,21,22 are
  1149590521, 3541224833, 23976429473, 61668651391.
All four are primes by exhaustive integer trial division up to their square roots (<250,000), and all are strictly increasing. The entire chain now has twenty literal primes at every order 3..22. The exact all-candidate lists at parent orders 18..21 and each candidate's least divisor (0 means certified prime) are:
```json
[
  {
    "n": 18,
    "H": 540940991,
    "candidate": [
      2345680869,
      4988357677,
      1847343333,
      7827965807,
      2316191347,
      1482502821,
      4121336781,
      2652488003,
      2049523909,
      2425746419,
      1545309435,
      1789747949,
      1627071871,
      1460454379,
      1311491219,
      1149590521,
      1088499601,
      1024829147
    ],
    "least": [
      3,
      331,
      3,
      3659,
      27431,
      3,
      3,
      11,
      22679,
      73,
      3,
      11,
      1229,
      53,
      2309,
      0,
      7,
      23
    ]
  },
  {
    "n": 19,
    "H": 1149590521,
    "candidate": [
      6569362161,
      14569180863,
      5481398109,
      23150773889,
      6450171977,
      4524996123,
      11953071521,
      7570997113,
      5691916613,
      6831864715,
      4021478639,
      4988885345,
      4484672315,
      3994941653,
      3541224833,
      2296553071,
      2845622345,
      2681773761,
      1927010591
    ],
    "least": [
      3,
      3,
      3,
      109,
      17,
      3,
      4001,
      941,
      4493,
      5,
      17,
      5,
      5,
      19,
      0,
      61,
      5,
      3,
      11
    ]
  },
  {
    "n": 20,
    "H": 3541224833,
    "candidate": [
      23976429473,
      54793318303,
      21400974937,
      87319681489,
      22849814909,
      18171953287,
      44741217559,
      27852870443,
      20645443233,
      25083011299,
      14988430749,
      18157079249,
      16213024055,
      14354590873,
      8113260077,
      8496345741,
      10129609815,
      9527093421,
      7793163667,
      6055499103
    ],
    "least": [
      0,
      211,
      29,
      31,
      71,
      0,
      17,
      0,
      3,
      443,
      3,
      29,
      5,
      7,
      13,
      3,
      3,
      3,
      563,
      3
    ]
  },
  {
    "n": 21,
    "H": 23976429473,
    "candidate": [
      64233986623,
      386203822175,
      163984141113,
      609482926281,
      169833861829,
      141698728003,
      312935218527,
      194534550165,
      147418505305,
      172313330101,
      108496912199,
      127065103517,
      110522617111,
      98750609739,
      61668651391,
      62099770005,
      71538534469,
      67246942529,
      57750310151,
      47043638617,
      44511410297
    ],
    "least": [
      3119,
      5,
      3,
      3,
      59,
      7,
      3,
      3,
      5,
      11,
      13,
      11,
      241,
      3,
      0,
      3,
      127,
      13,
      4751,
      1423,
      59
    ]
  }
]
```
Orders 18,19,21 each have exactly one prime child in this fresh-sink model on the selected path; order 20 has three (labels 0,5,7). Thus a simple small-prime fence can eliminate many but not all forks; actual primality remains necessary. The selected order-21 and order-22 counts were also checked independently by the ordinary forward endpoint subset DP, not only the expansion formula.

## Replay
The exact candidate bank uses Float64 only as a storage type for integers; all products, partial sums and DP entries are checked for safe integer representation. The independent final check uses a folded mask per endpoint (removes its own bit), halving the table size. The last trial division is exact for these counts, as all products and tested squares remain in the safe integer range. The replay for order 21 may take tens of seconds and uses large arrays.

```js
function run(rows){const n=rows.length,M=1<<n, b=new Float64Array(M*n),h=new Float64Array(M),full=M-1;let peak=0;for(let s=1;s<M;s++){let mask=s;while(mask){let z=mask&-mask,a=31-Math.clz32(z),rest=s^z;mask^=z;if(!rest)b[s*n+a]=1;else{let p=rows[a]&rest,x=0;while(p){let y=p&-p;let j=31-Math.clz32(y);p^=y;x+=b[rest*n+j];}if(!Number.isSafeInteger(x))throw Error('unsafe DP');b[s*n+a]=x}h[s]+=b[s*n+a];if(!Number.isSafeInteger(h[s]))throw Error('unsafe total')}peak=Math.max(peak,h[s]);}let v=Array(n).fill(h[full]);for(let s=1;s<full;s++){let mask=s,weight=h[full^s];while(mask){let z=mask&-mask,a=31-Math.clz32(z);mask^=z;let term=b[s*n+a]*weight;if(!Number.isSafeInteger(term)||!Number.isSafeInteger(v[a]+term))throw Error('unsafe product');v[a]+=term;}}return {H:h[full],candidate:v,peak}}
function factor(n){if(n%2===0)return 2;for(let p=3;p*p<=n;p+=2)if(n%p===0)return p;return 0}
function endpoint(rows){let n=rows.length,M=1<<n,dp=new Float64Array(M*n);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;for(let s=1;s<M;s++){let mask=s;while(mask){let z=mask&-mask,i=31-Math.clz32(z);mask^=z;let v=dp[s*n+i];if(!v)continue;let p=rows[i]&~s;while(p){let b=p&-p,j=31-Math.clz32(b);p^=b;let k=(s|b)*n+j;dp[k]+=v;if(!Number.isSafeInteger(dp[k]))throw Error('overflow')}}}return [...dp.slice((M-1)*n)]}
function correct(rows){let c=run(rows),n=rows.length,reverse=rows.map((v,i)=>((1<<n)-1)^v^(1<<i)),E=endpoint(rows),B=endpoint(reverse);return {...c,E,B,candidate:c.candidate.map((v,i)=>v+B[i]-E[i])}}
function endpointFold(rows){let n=rows.length,M=1<<n,D=1<<(n-1),dp=Array.from({length:n},()=>new Float64Array(D));const cut=(s,i)=>((s>>>(i+1))<<i)|(s&((1<<i)-1));for(let i=0;i<n;i++)dp[i][0]=1;for(let s=1;s<M;s++){let m=s;while(m){let z=m&-m,i=31-Math.clz32(z);m^=z;let v=dp[i][cut(s,i)];if(!v)continue;let p=rows[i]&~s;while(p){let b=p&-p,j=31-Math.clz32(b);p^=b;let u=cut(s|b,j),x=dp[j][u]+v;if(!Number.isSafeInteger(x))throw Error("unsafe");dp[j][u]=x}}}return dp.map(a=>a[D-1]);}
const targets=[0,1,1,0,0,4,0,7,2,0,8,4,10,2,5,15,14,0,14];
let rows=[2,4,1];
for(let a of targets.slice(0,15)){let n=rows.length;rows=[...rows.map((v,i)=>v+(i===a?0:1<<n)),1<<a]}
let expected=[1149590521,3541224833,23976429473,61668651391];
for(let i=0;i<4;i++){
 let n=rows.length,a=targets[15+i],c=correct(rows),d=c.candidate[a];
 if(d!==expected[i]||factor(d)!==0)throw Error('prime extension');
 rows=[...rows.map((v,j)=>v+(j===a?0:1<<n)),1<<a];
}
let final=endpointFold(rows).reduce((a,b)=>a+b,0);
if(final!==expected[3])throw Error('direct replay');
console.log(rows.length,final)
```

Archive lenses: [unit-contact crowding](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/collatz_unit_contact_crowding_20261202/README.md), [named determinant deck](https://github.com/eliottcassidy2000/each-problem/commit/87e1d76d63184ec569f3fb64df562c1f679b9151), [marked endpoint resolvent](https://github.com/eliottcassidy2000/math/commit/360b7d3c080b10cc18e7c6e68918255e94cdde5b), and the [finite CRT shield in the alternative reserve clock](https://github.com/eliottcassidy2000/math/commit/f0b29f3d9bcfd855d9a4167b94191617e7d5ee09). Here a literal renewed port and finite residue steering work together, but there is no universal prime selection guarantee or Collatz proof.
