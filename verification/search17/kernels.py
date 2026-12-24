"""Local kernels H on the weight-eight support, and how H can meet the hull."""
import copy
import functools
import itertools
from functools import lru_cache

from frames import standard
from model import coordinates,gram,lift_coordinate,nullspace,reduced_basis,span,symp
from symmetry import automorphisms,closure


def normalize_word(w,p,m):
    out=0
    for i in range(m):
        letter=((w>>i)&1)|(((w>>(m+i))&1)<<1)
        distinguished=((p>>i)&1)|(((p>>(m+i))&1)<<1)
        assert distinguished
        table={1:[0,2,1,3],2:[0,1,2,3],3:[0,1,3,2]}[distinguished]
        v=table[letter]
        out|=(v&1)<<i;out|=(v>>1)<<(m+i)
    return out


def kernel(H,m):
 H=reduced_basis(H);p=((1<<m)-1)<<m;K=[];seen=[p]
 assert p in span(H) and 2<=len(H)<=4 and all(symp(p,h,m)==0 for h in H)
 for h in H:
  if len(reduced_basis(seen+[h]))>len(seen):K.append(h);seen.append(h)
 assert len(K)==len(H)-1
 return K


def project(e,K,m):return e^(K[0] if symp(e,K[1],m) else 0)^(K[1] if symp(e,K[0],m) else 0)


def permute_word(w,order,m):
 return sum(((w>>old)&1)<<new | ((w>>(m+old))&1)<<(m+new) for new,old in enumerate(order))


def original_contexts(H,m,Gamma,*,with_group=False):
 """Return a site-normalized H and ALL GL(g,2) radical identifications.

 No suffix symmetry is assumed. A context fixes the images of the exact
 basis nullspace(Gamma); prefix actions must fix those classes individually.
 """
 H=reduced_basis(H);K=kernel(H,m);p=m-1;R=((1<<m)-1)<<m
 assert all((w&((1<<m)-1)) or w in (0,R) for w in span(H))
 Kr=[lift_coordinate(c,K) for c in nullspace(gram(K,m),len(K))]
 g=len(Kr);t=len(K)-g;assert t in (0,2)
 assert len(Gamma)==2*p-len(K) and len(nullspace(Gamma,len(Gamma)))==g
 tags=[sum(((r>>i)&1)<<j for j,r in enumerate(Kr)) for i in range(m)]
 anchors=[];seen=[]
 for i in range(p):
  if len(reduced_basis(seen+[tags[i]]))>len(seen):anchors.append(i);seen.append(tags[i])
  if len(seen)==g:break
 assert len(anchors)==g
 order=anchors+[i for i in range(m) if i not in anchors]
 H=reduced_basis([permute_word(h,order,m) for h in H]);K=kernel(H,m)
 Kr=[lift_coordinate(c,K) for c in nullspace(gram(K,m),len(K))]
 pair=next(((u,v) for u in K for v in K if symp(u,v,m)),None)
 assert (pair is not None)==bool(t)
 frame=standard(m);rad=nullspace(Gamma,len(Gamma));actions=[];physical_order=None
 if with_group:
  maps,physical_order=automorphisms(H,m,[R]);actions=maps
 contexts=[]
 for rows in itertools.product(range(1,1<<g),repeat=g):
  if len(reduced_basis(rows))!=g:continue
  images=[lift_coordinate(c,Kr) for c in rows]
  tags=[sum(((r>>i)&1)<<j for j,r in enumerate(images)) for i in range(m)]
  assert len(reduced_basis(tags[:g]))==g and functools.reduce(int.__xor__,tags,0)==0
  low=[]
  for i,z in enumerate(frame.E[:p]):
   a=coordinates(tags[i],tags[:g]);v=z^lift_coordinate(a,frame.E[:g])
   assert all(not symp(v,r,m) for r in images)
   if pair:v=project(v,pair,m)
   low.append(v)
  G=gram(low,m);assert len(reduced_basis(G))==t and not any(G[:g])
  group=[[1<<i for i in range(p)]]
  if with_group:
   gens=[]
   for apply in actions:
    if any(apply(r)^r not in (0,R) for r in images):continue
    A=[coordinates(apply(z),frame.R+frame.E)>>1 for z in frame.E[:p]]
    assert all(a<1<<p for a in A);gens.append(A)
   group=closure(gens,p)
  contexts.append(dict(g=g,t=t,radical_coeff=rad,radical_images=images,tags=tags,Gram=G,group=group,physical_order=physical_order))
 assert len(contexts)==(1,1,6,168)[g]
 return H,order,contexts


def original_orbits(H,m,contexts):
 """Joint prefix physical action on ALL radical identifications.

 This is separate from within-context prefix pruning. Its generators need
 not fix individual radical images; every orbit member is recorded.
 """
 R=((1<<m)-1)<<m;frame=standard(m)
 key=lambda images:tuple(coordinates(r,frame.R+frame.E)>>1 for r in images)
 lookup={key(c['radical_images']):i for i,c in enumerate(contexts)}
 assert len(lookup)==len(contexts)
 maps,order=automorphisms(H,m,[R]);parent=list(range(len(contexts)))
 def find(i):
  while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
  return i
 for apply in maps:
  image=[lookup[key([apply(r) for r in c['radical_images']])] for c in contexts]
  assert sorted(image)==list(range(len(contexts)))
  for i,j in enumerate(image):
   a,b=find(i),find(j)
   if a!=b:parent[max(a,b)]=min(a,b)
 groups={}
 for i in range(len(contexts)):groups.setdefault(find(i),[]).append(i)
 return dict(orbits=[dict(representative=i,members=members) for i,members in sorted(groups.items())],physical_group_order=order)


@lru_cache(maxsize=32)
def template(H,m,with_group):
 q=len(H)-1;t=len(reduced_basis(gram(H,m)));g=q-t;b=2*(m-1)-q
 assert t in (0,2) and 0<=g<=3
 Gamma=[0]*b
 for i in range(0,b-g,2):Gamma[i]=1<<(i+1);Gamma[i+1]=1<<i
 return original_contexts(list(H),m,Gamma,with_group=with_group)


def kernel_contexts(H,m,Gamma,*,with_group=False):
 H=tuple(reduced_basis(H));q=len(H)-1;t=len(reduced_basis(gram(H,m)));g=q-t
 assert len(Gamma)==2*(m-1)-q
 rad=nullspace(Gamma,len(Gamma));assert len(rad)==g
 normalized,order,contexts=template(H,m,with_group)
 # Prefix images, tags, Gram and physical groups depend on H, never Gamma.
 # The basis AND ORDER of rad(Gamma) are the original function's actual basis.
 return list(normalized),list(order),[dict(c,radical_coeff=list(rad)) for c in contexts]


@lru_cache(maxsize=64)
def orbit_template(H,m,images):
 return original_orbits(list(H),m,[dict(radical_images=list(v)) for v in images])


def identification_orbits(H,m,contexts):
 return copy.deepcopy(orbit_template(tuple(H),m,tuple(tuple(c['radical_images']) for c in contexts)))
