# One selective bit instead of an ordered pair: 389–431

Responds to the [seminar question](https://app.slack.com/archives/C0CR5PHT4LR/p1797319631691469) about the [first triple-ribbon separation](https://github.com/eliottcassidy2000/math/blob/5c0d9b29e1cb32f5958a151e4149d9748f547175/research/gilbreath-three-site-ribbons-hierarchy-and-prime-replay.md). At centered-screen depth two, the seven consecutive primes (389,397,401,409,419,421,431) give seed candidates (0,x,y,0) with x,y∈{1,3}. Write d=|x−y|. The two arms return l=|x−d| and r=|y−d|. The child output is |l−r|.

* If d=2, both arms return 1, independent of the choice of x or y. Keep no extra information.
* If d=0, the shared equation is x=y. Keep just the selector of 1 or 3, equivalently the second binary digit of the local height on each side, and join the two arms on that bit. Both compatible pairs return zero at the child. Without the bit both arms admit 1 and 3 under d=0, and matching those marginals admits the false result 2. The extra bit is therefore minimal for deterministic gluing on this summary.

This generalizes to (0,x,y,0) with x,y∈{a,3a}, a>0, replacing the bit by the selector of a or 3a. At the first mixed-parity comparison, zero against an odd height, the cap-three rule returns the odd high bit unchanged because the even input is fixed to zero. There is no nonlinear branch to pay for there. The known middle height d does not need a wider register: only its zero fiber hides an outcome-relevant choice. A separate central check that reads just d cannot detect the defect; the selector targets the pair equality within its zero fiber. This is the same distinction as a complete reciprocal arm versus one preserving the named slot.

**Prime replay.** On odd primes below 100,000, scan centered depths 1–48 for this four-screen shape, with any positive a. There are two occurrences, both at depth two and a=1; both retain the false upper value if the selector is dropped. The other window is (15497,15511,15527,15541,15551,15559,15569). This is a minimal certificate for these windows, not a uniform one-bit policy for arbitrary prime histories.

~~~js
const N=100000, mark=new Uint8Array(N), primes=[];
for(let j=2;j<N;j++)if(!mark[j]){if(j>2)primes.push(j);for(let k=j*j;k<N;k+=j)mark[k]=1;}
const z=primes.slice(1).map((p,i)=>(p-primes[i])/2);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function S(t,i){let a=z.slice(i,i+t+1),G=a.reduce((g,v)=>gcd(g,v-a[0]),0),b=a.reduce((u,v,j)=>(j&t)===j?u^v:u,0);if(!G)return [0];let ret=[];for(let v=(b&(G&-G))?G:0;v<=Math.max(...a)-Math.min(...a);v+=2*G)ret.push(v);return ret;}
let shapes=0,sep=0,ex=[];
for(let t=1;t<=48;t++)for(let i=0;i+3+t<z.length;i++){
 const A=[0,1,2,3].map(j=>S(t,i+j));if(String(A[0])!=="0"||String(A[3])!=="0"||A[1].length!==2||String(A[1])!==String(A[2])||!A[1][0]||A[1][1]!==3*A[1][0])continue;shapes++;
 const M=[0,1,2].map(j=>S(t+1,i+j)),L=S(t+2,i),R=S(t+2,i+1),F=S(t+3,i);
 const left=[],right=[];for(let x of A[1])for(let y of A[2]){let d=Math.abs(x-y),l=Math.abs(x-d),r=Math.abs(y-d);if(M[1].includes(d)&&M[0].includes(x)&&L.includes(l))left.push([d,+(x===A[1][1]),l]);if(M[1].includes(d)&&M[2].includes(y)&&R.includes(r))right.push([d,+(y===A[2][1]),r]);}
 const old=new Set(),joined=new Set();for(let [d,u,l] of left)for(let [e,v,r] of right)if(d===e&&F.includes(Math.abs(l-r))){old.add(Math.abs(l-r));if(d!==0||u===v)joined.add(Math.abs(l-r));}
 if(joined.size!==1||!joined.has(0))throw Error([t,i,A,M]);
 if(old.size>1){sep++;if(ex.length<5)ex.push([t,primes.slice(i,i+t+5),A[1]]);}
}
console.log({shapes,sep,ex});
~~~
