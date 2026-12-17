# Shared square guards: a sharp 3-to-5 change in certificate size

The [two-read stopping rule](https://github.com/eliottcassidy2000/math/blob/b75dacaded34bb192f91d7e72023a67781e05c78/research/collatz-responsive-disk-unequal-scales-two-square-cutoff.md) asks how much precision detects a conflict. Here the question is how many named reads must stay together. This is a local full-disk model, not a claim that these banks occur in a Collatz orbit or that the width-84 scan is closed.

**Theorem.** For reads (T-r_i) on the full disk Z_p, take the largest possible size of an inclusion-minimal family whose joint square test fails modulo p^(2k+1). This size is exactly k+3 for p=3, and 3*2^k for p=5. The extremal families below first fail exactly at that precision, and deleting any one read leaves a common p-adic solution. All slopes are one and all roots are distinct.

## One digit, with the place parity retained

Within a disk of depth d, group the active roots by their digit c modulo the next power. Choices of T outside a root's next digit give valuation d, with leading digit x-c where x is the chosen next digit. If d is odd, every off-root digit fails that read; two distinct occupied digits therefore give a two-read obstruction relative to the disk. For a single occupied digit the entire family can be carried down one level, provided there are still more digits to read. At an even depth, the allowed first digits for a root digit c are c+Q, where Q contains zero and the nonzero squares. A digit in the common intersection with no roots in it is already a full p-adic success. At an occupied allowed digit, all reads in other digits are satisfied once and for all; recurse on the remaining reads only.

For p=3, Q={0,1}. A single occupied digit has a valid empty digit; two occupied digits admit exactly one of the two, and the other needs just one representative when writing an exclusion certificate. Three occupied digits are vetoed by three representatives.

For p=5, Q={0,1,4}. Two neighboring digits admit both and only those digits. Two nonneighbors have a valid empty digit. Three occupied digits either are consecutive cyclically, in which case only their middle digit is allowed, or admit no digit; check this by intersecting translates of {-1,0,1}. Any four or more occupied digits contain a triple of the latter kind. So a certificate either combines two independent child certificates, uses one child certificate and two representatives, or costs at most three.

For a finite precision, stop when no unread digit remains: all currently active reads vanish at the prescribed precision and pass. Let B(L) be the upper bound for an even-depth disk with L digits remaining. At L=1 it is three at both primes. At an odd-depth disk with L-1>=2 digits, a failing family can be certified by at most max(2,B(L-2)) reads. Thus for odd L>=3 the even-depth bound grows by at most +1 at 3 and obeys max(2B(L-2),B(L-2)+2,3)=2B(L-2) at 5. Representatives used in a certificate preserve the first-level occupied digits, so the certificate cannot reopen an already closed branch. This proves the upper bounds.

## Matching constructions

At 3 start with R_0={0,1,2} and use R_(k+1)=9R_k union {2}. The digit-2 read forces the only surviving digit to be 0; the following odd level forces T=0 mod 9 and rescaling removes a square factor. If the new read is removed, T=1 works outright. If an old read is removed, lift its witness by multiplication by 9, which satisfies the digit-2 read. The seed fails mod 3 and every pair has a common 3-adic value of T.

At 5 start with R_0={0,1,3} and use R_(k+1)=25R_k union (1+25R_k). The only possible first digits are 0 and 1. Each forces its second digit to be zero at the odd level, and after rescaling gives an independent copy of the earlier test. Removing a read opens its own branch without disturbing any read in the other one. The seed fails mod 5 but every pair admits either an appropriate root or an allowed empty digit, hence an exact 5-adic witness.

These recurrences also preserve the exact first rejection: before the two new digits are read a branch can pass; once read, it has exactly the previous family's precision minus two, with all off-branch readings already settled. Consequently mod 3^7 the extremal bank needs 6 reads, whereas mod 5^7 it needs 24. The change is caused by mutual compatibility of two distinct occupied digits at an even level, not just the size of the alphabet. This realizes, in one concrete arithmetic model, the distinction between retaining one marked path and retaining two still-viable marks. It rules out any fixed-size subset audit for arbitrary banks of common-register square reads, even at a fixed odd prime.

## Replay (JavaScript)
```js

function roots(p,k){if(!k)return p===3?[0,1,2]:[0,1,3];
 let r=roots(p,k-1).map(x=>p*p*x);return p===3?[...r,2]:[...r,...r.map(x=>x+1)];}
function squares(q){const out=new Uint8Array(q);for(let x=0;x<q;x++)out[x*x%q]=1;return out;}
function possible(rs,q,omit=-1){let S=squares(q);for(let x=0;x<q;x++)if(rs.every((r,j)=>j===omit||S[(x-r%q+q)%q]))return x;return -1;}
const summary=[];
for(let p of [3,5])for(let k=0;k<=(p===3?4:3);k++){const rs=roots(p,k),q=p**(2*k+1);
 if(possible(rs,q)!==-1||possible(rs,q/p)===-1||rs.some((_,i)=>possible(rs,q,i)===-1))throw Error('construction');
 summary.push([p,k,q,rs.length]);}
for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)for(let c=b+1;c<5;c++)
 if(possible([a,b,c],5)!==-1 && ![a,b,c].includes(possible([a,b,c],5)))throw Error('empty child');
for(let a=0;a<5;a++)if(!Array.from({length:5},(_,i)=>i).filter(i=>i!==a).some((x,i,A)=>A.slice(i+1).some((y,j,B)=>B.slice(j+1).some(z=>possible([x,y,z],5)===-1))))throw Error('quadruple');
console.log(summary);

```
