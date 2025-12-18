import numpy as np
P = 700000
T=313.15
Tc=405.4
w=0.256
R=8.314
Pc=1.1353*10**7
Tr=T/Tc
a_critique=0.45724*(R**2 * Tc**2)/Pc
b = (0.07780*R*Tc)/Pc
K=0.37464+1.54226*w-0.26992*w**2
Alpha=(1+K*(1-Tr**0.5))**2
a=a_critique*Alpha
print(f"a_critique = {a_critique:.6e} ")
print(f"b = {b:.6e} m^3/mol")
print(f"Tr = {Tr:.6f}")
print(f"K = {K:.6f}")
print(f"Alpha = {Alpha:.6e}")
print(f"a = {a:.6e}")
# Polynom: P*Vm**3 + ((P*b)-(R*T))*Vm**2 + (-(3*P*b)-(2*R*T*b)+a)*Vm + ((P*b**3)+(R*T*b**2)-(a*b)) = 0
coeffs = [P, (P*b)-(R*T), -(3*P*b)-(2*R*T*b)+a, (P*b**3)+(R*T*b**2)-(a*b)]
roots = np.roots(coeffs)
print('\nRacines (toutes) :')
for i, r in enumerate(roots, 1):
    if abs(r.imag) < 1e-8:
        print(f"  racine {i}: {r.real:.6e} m^3/mol (réelle)")
    else:
        print(f"  racine {i}: {r.real:.6e} + {r.imag:.6e}j (complexe)")
# garder uniquement les racines réelles et positives
real_roots = [r.real for r in roots if abs(r.imag) < 1e-8 and r.real > 0]
if real_roots:
    real_roots.sort()
    print('\nRacines réelles et positives (candidates Vm en m^3/mol) :')
    for i, r in enumerate(real_roots, 1):
        print(f"  candidate {i}: {r:.6e} m^3/mol    -> densité molaire = {1/r:.6e} mol/m^3")
    if len(real_roots) == 1:
        print('\nUne seule phase détectée (une racine réelle positive).')
    else:
        print('\nInterprétation : la plus petite racine correspond généralement à la phase liquide, la plus grande à la vapeur.')
else:
    print('\nAucune racine réelle positive trouvée.')

