# An exact all-depth run contrast: Rules 210, 150 and 30

The [Rule 30 finite-row inverse](https://github.com/eliottcassidy2000/math/blob/82b176baa9d83e04cca2634011099801273187e5/research/rule30-run-minima-through-23-ternary-inverse-register.md) has growing minimum run counts across the verified depths. Two related Wolfram rules have different sharp behavior at **every** depth, and their simplest extremal targets have exact ancestry tests. Use finite rows with zero exterior and count runs of ones without reducing modulo two.

## Rule 210: two runs are necessary and sufficient at every positive depth

With bits l,c,r, Rule 210 is l XOR (r AND NOT c). It is left-permutive. To invert it, read a target from the right: the new input bit is w=e XOR (b AND NOT a) for right pair (a,b), and the new pair is (w,a). For a target consisting of one nonempty block of ones, the inverse register becomes 10 after the first one and 11 after every subsequent one. With target zeros it then cycles between 01 and 10 (starting from 10 or after leaving 11). The left exterior never becomes zero. Thus no one-run target has even one finite predecessor.

On rows supported on a single parity class, the nonlinear product is zero and Rule 210 equals Rule 90. The next row stays on a single parity class, of opposite parity. More strongly, a finite target on one parity class can only have a **parity-supported finite predecessor**: over right-finite rows the linear Rule 90 inverse is uniquely obtained by sweeping from the zero right exterior. It lies on the opposite parity class, so it also solves Rule 210, and left permutivity guarantees uniqueness there too. It need not be left-finite unless the stated factors divide.

Rescale to the parity lattice. Up to a row translation each step is multiplication by 1+X over F_2. A target of two singleton runs with physical separation 2m, m>=1, therefore has a finite d-step predecessor exactly if

    (1+X)^d divides 1+X^m, or equivalently d <= 2^nu_2(m).

The equality uses the fact that 1+X to multiplicity one divides 1+X^u when u is odd, and Frobenius raises multiplicities by powers of two. For any positive d choose m to be a power of two at least d, and take the quotient polynomial as the precursor. Thus the exact minimum is two. The formula also gives the shortest **parity-supported two-point target**, without claiming minimal width among general two-run words. The same result applies to the reflected Rule 154.

## Rule 150: a solid block has an exact cube-root test

The linear update is multiplication by 1+X+X² up to translation. For the block of m ones the target is (1+X^m)/(1+X). The quadratic's roots have order three, are simple, and are not roots of the denominator. Thus for a positive d a finite ancestor exists exactly if

    3 divides m and d <= 2^nu_2(m).

The smallest solid target block is 3 times the least power of two at least d, and the run minimum is one at every depth. Rule 120 also has run minimum one, because a singleton simply shifts unchanged; Rule 180 has minimum one because every finite row has a finite predecessor, as explained in the Rule 30 note.

These examples share the marked Pascal carrier on their specified invariant sets. The nonlinear Rule 210 can keep exactly two runs at arbitrarily large prescribed depths by changing the finite seed. None of these controls supplies the unknown interior parity of the *fixed single seed* in Rule 30, or an integer Gilbreath result.

## Exact replay

Direct finite inversion tests both factor criteria at distances or lengths 1–80 and depths 1–24 (3,840 tests). The generous zero padding in the replay is not used in the proofs.
```js
function evolve(x,rule){
 const l=x<<1n,r=x>>1n;
 if(rule===210)return l^(r&~x);
 if(rule===150)return l^x^r;
 throw rule;
}
const O=768n;
function ancestor(y,depth,g){
 for(let t=0;t<depth;t++){
   let a=0,b=0,z=0n;
   for(let n=y.toString(2).length;n>=0;n--){
     const w=Number((y>>BigInt(n))&1n)^g(a,b);
     if(w&&n>0)z|=1n<<BigInt(n-1);
     if(n===0&&w)return false;
     b=a;a=w;
   }
   if(a||b)return false;
   y=z;
 }
 return true;
}
const v=m=>m&-m;
let checks=0;
for(let m=1;m<=80;m++)for(let d=1;d<=24;d++){
 const y=(1n<<O)|(1n<<(O+BigInt(2*m)));
 if(ancestor(y,d,(a,b)=>b*(1-a))!==(d<=v(m)))throw [210,m,d];
 const run=((1n<<BigInt(m))-1n)<<O;
 if(ancestor(run,d,(a,b)=>a^b)!==(m%3===0&&d<=v(m)))throw [150,m,d];
 checks+=2;
}
console.log(checks);
```
