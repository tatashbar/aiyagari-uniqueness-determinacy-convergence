from fractions import Fraction as F
r=F(1,5);d=F(1,10);g0=r;Yz=F('.75');u=v=F('.001');w=F('.022');tot=u+v+w
earn=[1+u,r+v-r*u,r**2+w-r*v,r**3-r*w]
alpha=(r-d)*tot/((r-d)*tot+sum(earn)+Yz/2)
expo=F('.0924')
