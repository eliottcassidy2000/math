"""Requires libz3.so.4 (not the Python z3 package). TIMEOUT is milliseconds."""
import ctypes as C, json,sys
D=json.load(open(sys.argv[1] if len(sys.argv)>1 else '/tmp/moore-mod18-affine.json'))
L=C.CDLL('libz3.so.4')
P=C.c_void_p
L.Z3_mk_config.restype=P;L.Z3_mk_context.argtypes=[P];L.Z3_mk_context.restype=P
L.Z3_eval_smtlib2_string.argtypes=[P,C.c_char_p];L.Z3_eval_smtlib2_string.restype=C.c_char_p
conf=L.Z3_mk_config();ctx=L.Z3_mk_context(conf)
def x(s,i):return f'x_{s}_{i}' if i else '#b00'
f=[f'(set-option :timeout {sys.argv[2] if len(sys.argv)>2 else 15000})','(set-option :produce-models true)']
for s in range(10):
 for i in range(1,10):f += [f'(declare-const {x(s,i)} (_ BitVec 2))',f'(assert (not (= {x(s,i)} #b11)))']
f+=['(define-fun inc ((x (_ BitVec 2))) (_ BitVec 2) (ite (= x #b10) #b00 (bvadd x #b01)))',
     '(define-fun inc2 ((x (_ BitVec 2))) (_ BitVec 2) (inc (inc x)))']
funs=[lambda a:a,lambda a:f'(inc {a})',lambda a:f'(inc2 {a})']
for counts,slots in D['remaining']:
 for t,n in enumerate(counts):
  bits=[]
  for s,i,j,c in slots:
   dij=funs[(t-c)%3](x(s,i))
   bits.append(f'(ite (= {x(s,j)} {dij}) (_ bv1 4) (_ bv0 4))')
  if len(bits)>1:
   v=f'(bvadd {" ".join(bits)})'
  elif bits:v=bits[0]
  else:v='(_ bv0 4)'
  f.append(f'(assert (= {v} (_ bv{n} 4)))')
g='\n'.join(f)
ans=L.Z3_eval_smtlib2_string(ctx,(g+'\n(check-sat)').encode()).decode().strip();print(ans,flush=True)
if ans=='sat':print(L.Z3_eval_smtlib2_string(ctx,b'(get-model)').decode())
