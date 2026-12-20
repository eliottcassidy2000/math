# Twenty lanes survive three erasures by an affine-plane lift

The [18-lane obstruction](https://github.com/eliottcassidy2000/math/blob/27598fb40df3481e35ace38cca8fe30d10f5ba4b/research/riemann-elliptic-three-erasure-eighteen-lane-obstruction.md) and the construction here leave the unrestricted optimum at **19 or 20**. Within the framework that retains the 16 affine-plane columns and names nine affine line rows, exactly four added lanes are needed. This is an infinite local-trace identification bank, not a finite rank algorithm or a cryptographic construction.

Use the [16-point AG(2,4) two-erasure bank](https://github.com/eliottcassidy2000/math/blob/e39b351425036b5448fe0de39c423c1eb3dc76b8/research/shannon-elliptic-two-erasure-sharp-affine-plane-16.md). Its line code has dimension nine; it is even, has distance four, and its only weight-four words are lines. Pick nine independent lines drawn from four parallel classes (the replay chooses explicit rows). Append one lane for each of the four directions. The lane’s functional on the affine code is the dot product with any line of its own direction. On a line row it reads zero for that parallel class, one for every other class.

For a named CM line R, let w be any original word other than 0 or R. The original two-erasure result ensures at least three nonzero coordinates outside R. If exactly three, replace w by w+R if necessary so it has at most two nonzero coordinates inside R. Evenness and distance four force exactly one inside. Hence the adjusted w is a weight-four line meeting R in one point. The new coordinate named by the direction of R is zero on R and one on that crossing line, and its value is unchanged by adding R. Thus the punctured distance rises to four for every named row. The original code already has full distance four. The direct replay additionally checks that all twenty lane columns are distinct and nonzero.

**Why three appended coordinates cannot work in this family.** Give each named line its support pattern among the appended coordinates. For any two named lines in different directions the old outside distance for one versus the other is three. Repair in both directions therefore requires their patterns to be incomparable. Choosing a representative from each direction gives an antichain. Three appended coordinates have room for at most three mutually incomparable patterns, so the named basis would have to come from at most three directions.

The span of any three parallel classes has rank at most eight. A change of affine coordinates puts their directions on vertical, horizontal, and diagonal. The first two classes span the seven-dimensional space of functions u(x)+v(y). The diagonal class has dimension four, and its three-dimensional subspace of binary affine functions of x+y already lies in u(x)+v(y). Thus it adds at most one rank. This excludes three appended lanes, even with a new choice of line basis, but does not exclude a redesigned 19-lane bank that need not contain the original affine plane.

Replay (Node); least significant row bit encodes the first named CM field:

~~~js
const mul=(a,b)=>{let c=0;for(let i=0;i<2;i++){if(b&1)c^=a;b>>=1;a<<=1;if(a&4)a^=7;}return c;};
const L=[];for(let s=0;s<4;s++)for(let b=0;b<4;b++){let row=0;for(let x=0;x<4;x++)row|=1<<(4*x+(mul(s,x)^b));L.push(row);}for(let b=0;b<4;b++)L.push(15<<(4*b));
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function basis(A){const P=new Array(16).fill(0),B=[];for(const [x0,i] of A){let x=x0;for(let j=15;j>=0&&x;j--)if((x>>j)&1){if(P[j])x^=P[j];else{P[j]=x;B.push(i);break;}}}return B;}
const ids=basis(L.slice(0,16).map((x,i)=>[x,i]));
const rows=ids.map(i=>[0,1,2,3].reduce((x,s)=>x|((Number(s!==i>>2))<<(s+16)),L[i]));
const cols=Array.from({length:20},(_,p)=>rows.reduce((s,x,i)=>s|((x>>p&1)<<i),0));
if(new Set(cols).size!==20||cols.includes(0)||rows.length!==9)throw Error("lanes");
let min=100;for(let a=1;a<512;a++){let x=0;for(let i=0;i<9;i++)if(a>>i&1)x^=rows[i];if(pc(x)<4)throw Error("global");for(let i=0;i<9;i++)if(a!==(1<<i))min=Math.min(min,pc(x&~rows[i]));}
if(min!==4)throw Error("split");
console.log({ids,cols,min});
~~~
