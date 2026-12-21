# A noncommuting primitive tower with a readable terminal count

[Euler’s returning terminal read](https://github.com/eliottcassidy2000/math/blob/ca5d1530acf637136569b0cc632c751b11edbc4a/research/chan-pak-terminal-root-returns-two-register-product.md) keeps the same mark, so its module multiplications commute. Moving the mark twice after a fixed-root fan produces a different, **noncommuting binary alphabet with no new common divisor in its marked pair**. One actual Hamilton count just before its last pivot is a coordinate of the returned pair. This does not show that those scalar counts hit every target.

## Physical rules and the two pivots

Use [Nemenyi’s rooted carry](https://github.com/eliottcassidy2000/math/blob/49256ebbbef23ceafe7955fb9c2a328f37493545/research/nemenyi-chan-pak-four-register-lock-escape-sevenfold-compiler.md): h=H(T), k counts two-path covers whose second path starts at the mark (allowing empty first path), e counts paths ending at the mark, and d is H after its deletion. Add a new vertex that beats only the mark among old vertices; F keeps the mark and J moves it to this newborn. The exact updates are
```
F: (h,k,e,d) -> (h+k−e, 2k−d, d, d)
J: (h,k,e,d) -> (h+k−e, h+k, h−e, h).
```
For J, a path ending at the newborn comes from one of the h−e old paths; a cover starting its second part at the newborn either leaves that part singleton (h choices) or then visits the old mark (k choices). The deletion is the old tournament. Any J produces the identity h−e=k−d in its output. Write this common coordinate u.

Start in that state; do F^r J J, r≥1. During the fan the coordinate d is fixed and k−d doubles. After F^r, the height is d+2^r u and k=d+2^r u, while e=d. Thus just after the first J the scalar Hamilton count is D=d+2^(r+1)u. After the second J the pair returns as
```
(d,u) -> (D,U) = (d+w u, 2d+w u),  w=2^(r+1).
```
The read D really occurs on the physical graph one vertex before this return. All steps preserve strongness once strong: the new vertex reaches the old marked vertex, which reaches the old tournament, and every old nonmark reaches the new one. Warm up from the directed edge marked at its source with FJJ. It supplies the strong returned pair (5,6) and terminal height 5. Subsequent r=1 or r=2 steps give terminal heights 29 and 53 on the first rung.

## Exact carry and decoding

The two matrices are [[1,4],[2,4]] and [[1,8],[2,8]], so the order of choices matters. They have power-of-two determinants. If d is odd and gcd(d,u)=1 this stays true: an odd common divisor of D,U divides d=U−D and w u=2D−U, hence divides u, and D is odd. Also U≡2 modulo 4; in the warm seed u≡2 modulo 4 already. Consequently
```
r = v₂(2D−U) − 2,    d=U−D,    u=(2D−U)/2^(r+1).
```
This decodes the unique last choice. In particular length j gives 2^j distinct **marked pairs** from the warm seed; no claim of distinct scalar heights follows from this. A single fixed odd prime ℓ can always be avoided by the terminal scalar on every next rung: if ℓ divides u neither child has ℓ|D; otherwise at most one of the two distinct multipliers 4,8 modulo ℓ can make D zero. This is not simultaneous control of arbitrarily many prime divisors, nor proof of any prime abundance.

Why both pivots matter: after F^r J with r≥1, the state has k=2d and h−e=d. Another F would send the entire four-register state to (3d,3d,d,d), a permanent common-divisor lock for this language. The second J produces height 3d at the *intermediate marked board*, but places the earlier primitive scalar height D into the named deletion register. Unlike the three-register lock, this leaves the returned pair primitive and ready for another choice. The marked deletion retains information that the exposed composite height does not.

This is an exact noncommuting answer to the terminal-return constraint. Like the [balanced anchor and window constructions](https://github.com/eliottcassidy2000/math/blob/869de5e88cd579bbdbe2e74fb88ab31ddef08cc4/research/gauss-chan-pak-companion-bands-and-module-valued-rung.md), it still needs a count-placement argument to address Chan–Pak.

## Literal replay through two binary rungs
```js
function append(A,u,move){
 A=A.slice();const b=A.length;for(let i=0;i<b;i++)if(i!==u)A[i]|=1<<b;
 A.push(1<<u);return [A,move==='J'?b:u];
}
function read(A,u){
 const n=A.length,N=1<<n,F=N-1, D=new Float64Array(N*n),E=new Float64Array(N*n),H=new Float64Array(N);H[0]=1;
 for(let i=0;i<n;i++){D[(1<<i)*n+i]=1;E[(1<<i)*n+i]=1;}
 for(let S=1;S<N;S++)for(let i=0;i<n;i++){
  const x=D[S*n+i],y=E[S*n+i];H[S]+=x;
  if(x)for(let a=A[i]&~S;a;a&=a-1){const b=a&-a,j=31-Math.clz32(b);D[(S|b)*n+j]+=x;}
  if(y)for(let a=(F^A[i]^(1<<i))&~S;a;a&=a-1){const b=a&-a,j=31-Math.clz32(b);E[(S|b)*n+j]+=y;}
 }
 let k=0;for(let S=1;S<N;S++)if(S>>u&1)k+=E[S*n+u]*H[F^S];
 return [H[F],k,D[F*n+u],H[F^(1<<u)]];
}
function block(A,u,r){for(let i=0;i<r;i++)[A,u]=append(A,u,'F');[A,u]=append(A,u,'J');const terminal=read(A,u)[0];[A,u]=append(A,u,'J');return {A,u,terminal};}
const warm=block([2,0],0,1);
let ct=0;
function check(B,d,u,left){
 const [h,k,e,del]=read(B.A,B.u);
 if(del!==d||h-e!==u||k-del!==u)throw Error("carry");
 ct++;if(!left)return;
 for(const r of [1,2]){
  const g=block(B.A,B.u,r),w=2**(r+1),D=d+w*u,U=2*d+w*u;
  if(g.terminal!==D)throw Error("count");
  check(g,D,U,left-1);
 }
}
if(warm.terminal!==5)throw Error("warm");
check(warm,5,6,2);console.log(ct);
```
