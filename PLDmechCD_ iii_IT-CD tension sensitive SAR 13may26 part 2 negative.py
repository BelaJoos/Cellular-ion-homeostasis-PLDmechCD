"""

The (B) models are variants  i,ii,iii,iv of  IT-CD (Ion homeostasis and 
membrane Tension homeostasis Charge Difference).  
For the (B) models, the water filtration co-efficient is set to a 
physiological value such that upon an instantaneous osmo-perturbation, 
the rate of cell swelling is realistic.The baseline Surface Area to 
Volume ratio for the (B) models corresponds to a sphere. Accordingly,  
any swelling strains the membrane; this allows for cell volume to 
act as a proxy for membrane tension in these toy models.   
Lytic tension is deemed to correspond to 4% areal strain.

Model iii (IT-CDtsSAR) exhibits rudimentary membrane tension homeostasis 
based on tension-sensitive membrane trafficking

The Model iii code has two parts, one for swelling (increasing volume)
to the maximum volume and one for shrinkage (decreasing volume). 

The following 
B-Model iii tsSAR 10sept25_Wneg.py
is the second part of Model iii (decreasing volume).

Figure 7 of BioRxiv paper

"""

import time
from scipy.integrate import odeint, quad
from math import pi
from math import exp, erf, log, pi
import numpy as sign
import matplotlib.pyplot as plt
# SPECIFIC VARIABLES
F = 96.485333  # pColoumb / fmol
R = 8.3144598  # pColoumb * mV / (K * fmol)
T = 310  # Kelvins
C = 20					#pColoumb / mV 	Membrane Capacitance
P_Na_L = 2.0e-3 * 0.815 #0.79#0.75 #1.6#0.95 #0.78 #2e-3				#um^3 / s		leak sodium permeability
P_K_L = 20.0e-3				#um^3 / s		leak sodium permeability
P_Cl_L = 2.5e-3 				#um^3 / s		leak chlroide permeability
Q_pump = 54.5				#pColoumb / s	Maximal sodium/potassium pump current

IA=3/10
Ninv=10*10
SOA=483.6 #500

CAP_mem = C / 2000 * SOA
PNAL = P_Na_L / 2000 * SOA
PClL = P_Cl_L / 2000 * SOA
PKL = P_K_L / 2000 * SOA
QP = Q_pump / 2000 * SOA


mii = 25 #initial intracellular insidol concentration
mie = 0 # fixed extracellular insidol concentration
mae = 40 #initial extracellular extose concentration

dN_Na_init = 0  # fmol	Initial Change In Intracellular Moles of Sodium
dN_K_init = 0  # fmol	Initial Change In Intracellular Moles of Potassium
dN_Cl_init = 0  # fmol	Initial Change In Intracellular Moles of Chloride
dN_anions =  0.0 #N_anions - 148.0*2000.0 * 2000.1983108247578/2000.0

N_Na_init = 0  # fmol			Initial Intracellular Moles of Sodium
N_K_init = 0  # fmol			Initial Intracellular Moles of Potassium
N_Cl_init = 0  # fmol			Initial Intracellular Moles of Chloride
W_init = 1000.0 # 2000
N_anions = 143270 
Na_conci_init =7.85# 10-1.25 # 21					#fmol / um^3	Initial intracellular sodium concentration
K_conci_init = 144.65# 145.0-1.25 #121					#fmol / um^3	Initial intracellular potassium concentration
Cl_conci_init =152.5- N_anions/W_init #155 - N_anions/W_init #9.55#9#11.0#7.0 #- 2.0 # 3.8	

U_KCl =  0 #1.3e-3				#fmol / (s * mV)	Potassium Chloride cotransporter strength
Na_conce = 142##5#10#5		#fmol / um^3		Extracellular bath sodium concentration
K_conce = 3 				#fmol / um^3		Extracellular bath potassium concentration
Cl_conce = 125#10 # 5#10#5# instead of 135.0			#fmol / um^3		Extracellular bath Chloride concentration
L_H2O = 2e-4			#um^3 (s bar)	Effective membrane water permeability
S_e = 290 + mae				#fmol / um^3		Total extracellular solute concentration
V_desired = -70.0 #-65.5			#mV				This is the desired starting potential

def Perfect_Sphere_SurfaceArea(W):

    AS = ((3 * W) / (((3 * W) / (4 * pi)) ** (1 / 3)))
    return AS


osmot = 0.0 #20
def Osmolyte_conc(t):
    if t==0:
        oc= -osmot #-40
    elif t<=100:
        oc= -osmot# -40
        #OA=490
    elif t>100:
        oc= -osmot# -25
    else :
        oc =  -osmot#-25#-20 #-20*math.sin((2*pi*(t-50))/period)
    return oc #0#oc #oc #0

PSAinit = Perfect_Sphere_SurfaceArea(1000)
print('perfect sphere area for resting membrane = ', str(PSAinit))
W10x = 1050
PSA10x = Perfect_Sphere_SurfaceArea(W10x)
print('perfect sphere area for 1050 micro m3 = ', str(PSA10x))
'''
def calculate_operA(W):

    if SOA > Perfect_Sphere_SurfaceArea(W):
        return SOA  # Case when SOA > PSA(W)
    
    Nflat = max(0, (Perfect_Sphere_SurfaceArea(W) - SOA) // IA + 1)  # Integer division to get Nflat, initially 0
    
    if Nflat > Ninv:
        rupture_threshold = 1.04 * (SOA + Ninv * IA)
        if rupture_threshold >= Perfect_Sphere_SurfaceArea(W):
            return Perfect_Sphere_SurfaceArea(W)  # Rupture occurs
    
    return SOA + Nflat * IA  # General case when PSA(W) = SOA

'''
global OpAmax
Nflatmax = 46
OpAmax = SOA*1.02 + Nflatmax*IA
print('initial operation area = ', str(OpAmax))

def calculate_operA(W,t):
    global OpAmax

    PSA = Perfect_Sphere_SurfaceArea(W)  # Calculate PSA based on input W
    # Case 1:
    if OpAmax >= PSA:
        OpA = PSA
    # Case 2: PSA is greater than or equal to SOA + Nflatmax*IA 
    # membrane relaxes
    if PSA >= SOA + Nflatmax*IA:
        OpA = PSA
        

    # Case 3: PSA is within 2% tolerance of SOA
    if SOA + Nflatmax*IA > PSA >  SOA + (Nflatmax-3)*IA:
        OpA = SOA + Nflatmax*IA
        

    # Case 4: enough flacidity for reinvagination 3IA required
    if PSA <=  SOA + (Nflatmax-3)*IA:
    # Calculate Nflat based on the difference between PSA and SOA
        # Nflat = max(2, (PSA-SOA) // IA + 3 )
        Nflat =  (PSA-SOA) // IA + 3 
        # Integer division ensures an integer value for Nflat
        OpA = SOA + Nflat*IA

      
        
                
    return OpA 

def calculate_num_flattened(W):
    #operA = calculate_operA(W)
    PSA = Perfect_Sphere_SurfaceArea(W)
    if PSA >  SOA + (Nflatmax-3)*IA:
        Nflat = Nflatmax
    if PSA <=  SOA + (Nflatmax-3)*IA:
        #Nflat = max(2, (PSA-SOA) // IA + 3 ) 
        Nflat = (PSA-SOA) // IA + 3 
    return Nflat #(operA - SOA) / 3

def membranestrain(W):
    PSA = Perfect_Sphere_SurfaceArea(W)
    OA = SOA + calculate_num_flattened(W) * IA
    if OA > PSA:
        memstrain = 0
    else:
        memstrain = (PSA - OA)/OA
    return memstrain

N_mii = 25000

def mii_conc(dN_mii, W):
    res = (N_mii + dN_mii) / W
    return res

def N_miit(dN_mii):
    remaining = N_mii + dN_mii
    return remaining 

#Nflatmax = 6

Pmi=0.0 #0.01 * 1.50 *4 *1.0 *5.0#The permeability of the myo-inositol specific channels

"""
def mii_flux2(dN_mii, W): 
    global Nflatmax
    PSA = Perfect_Sphere_SurfaceArea(W)
    if PSA >  SOA + (Nflatmax-3)*IA:
        Nflat = Nflatmax
        flux_value = Pmi * Nflatmax * IA * mii_conc(dN_mii, W)
    if PSA <=  SOA + (Nflatmax-3)*IA:
        Nflat = max(2, (PSA-SOA) // IA + 3 ) 
        flux_value = Pmi * Nflat * IA * mii_conc(dN_mii, W)
    #flux_value = Pmi * (calculate_operA(W,t) - SOA) * mii_conc(dN_mii, W)
    return flux_value

"""

def mii_flux2(dN_mii, W): 
    global Nflatmax
    Nflat = calculate_num_flattened(W)
    flux_value = Pmi * Nflat * IA * mii_conc(dN_mii, W)
    #flux_value = Pmi * (calculate_operA(W,t) - SOA) * mii_conc(dN_mii, W)
    return flux_value

# Inner concentrations #

def Na_conc(W, N_Na):
    return (Na_conci_init * W_init + N_Na) / W

def K_conc(W, N_K):
    return (K_conci_init * W_init + N_K) / W

def Cl_conc(W, N_Cl):
    return (Cl_conci_init * W_init + N_Cl) / W

Na_conc_init = Na_conc(W_init, N_Na_init)
K_conc_init = K_conc(W_init, N_K_init)
Cl_conc_init = Cl_conc(W_init, N_Cl_init)

# Nernst potentials #
def E_Na(W, N_Na):
    return -R * T / F * log(Na_conc(W, N_Na) / Na_conce)

def E_K(W, N_K):
    return -R * T / F * log(K_conc(W, N_K) / K_conce)

def E_Cl(W, N_Cl):
    return R * T / F * log(Cl_conc(W, N_Cl) / Cl_conce)

############################## Currents #######################################
# Sodium Currents #

def I_Na_L(V, N_Na, W, t):  # Sodium Leak Current
    x = (F * V) / (R * T)
    return PNAL * F * x * ((Na_conc(W, N_Na) - (Na_conce * exp(-x))) / (1 - exp(-x)))


# Potassium Currents #

def I_K_L(V, N_K, W, t):  # Potassium Leak Current
    x = (F * V) / (R * T)
    return PKL * F * x * ((K_conc(W, N_K) - (K_conce * exp(-x))) / (1 - exp(-x)))


# Chloride Currents #

def I_Cl_L(V, N_Cl, W, t):  # Chloride Leak Current
    x = (F * V) / (R * T)
    return PClL * F * x * ((Cl_conc(W, N_Cl) - (Cl_conce * exp(x))) / (1 - exp(x)))

# Pump #
def I_pump(N_Na, W, t):  # Sodium/Potassium ATP-ase pump (Hamada et al. (2003))
    x = 0.62 / (1 + (6.7 / Na_conc(W, N_Na)) ** 3)
    y = 0.38 / (1 + (67.6 / Na_conc(W, N_Na)) ** 3)
    return QP * (x + y)
# ATP Current #
ATPperpA = 100. / 1.6 / 6.022


def ATPase_current(N_Na, W,t):
    return I_pump(N_Na, W, t) * ATPperpA  # amol/s



# Cotransporter #

def J_KCl(N_K, N_Cl, W):  # Potassium Chloride Flux (Blaesse et al., (2009))
    return 0  # (U_KCl * ((R * T) / F) * log((K_conc(W, N_K) * Cl_conc(W, N_Cl)) / (K_conce * Cl_conce)))
# Total Currents #

def I_Na_tot(V, N_Na, W, t):
    return I_Na_L(V, N_Na, W, t) + 3 * I_pump(N_Na, W, t)

def I_K_tot(V, N_Na, N_K, N_Cl, W,t):
    return I_K_L(V, N_K, W, t) - 2 * I_pump(N_Na, W, t) + F * J_KCl(N_K, N_Cl, W)


def I_Cl_tot(V, N_K, N_Cl, W,t):
    return I_Cl_L(V, N_Cl, W, t) - F * J_KCl(N_K, N_Cl, W)

def Sdw(dw):
    if dw < 0:
            Sdw = 0
    else: Sdw = 1
    return Sdw 

def Sdw2(dw):
    if dw > 0:
            Sdw = 0
    else: Sdw = 1
    return Sdw 

vf_counter = 0
def vf(k, t):
    global vf_counter, OpAmax
    N_Na, N_K, N_Cl, dN_mii, W = k
    dw =  L_H2O* R * T * (Na_conc(W, N_Na) + K_conc(W, N_K) + Cl_conc(W, N_Cl) + mii_conc(dN_mii, W) + (
                N_anions + dN_anions) / W - (S_e + Osmolyte_conc(t)))
    #Sidw =sign(dw)

    V = (F / CAP_mem) * (N_Na + N_K - N_Cl)

    f = [-(1e3 / F) * (I_Na_L(V, N_Na, W, t) + 3 * I_pump(N_Na, W, t)),

         -(1e3 / F) * (I_K_L(V, N_K, W, t) - 2 * I_pump(N_Na, W, t)) - 1e3 * J_KCl(N_K, N_Cl, W),

         (1e3 / F) * ( I_Cl_L(V, N_Cl, W, t)) - 1e3 * J_KCl(N_K, N_Cl, W),

         -mii_flux2(dN_mii, W), #*(Sdw(dw)) + mii_flux(dN_mii, W)*(Sdw2(dw))),

         dw] # L_H2O * R * T * (Na_conc(W, N_Na) + K_conc(W, N_K) + Cl_conc(W, N_Cl) + mii_conc(dN_mii, W) + (
              #      N_anions + dN_anions) / W - (S_e + Osmolyte_conc(t)))]
    vf_counter += 1
    return f


# ODE solver parameters #

abserr = 1.0e-10  # e-12
relerr = 1.0e-10  # e-12

run_stoptime =  8000 #10000 #100.0 + 6200.0 - 125.94 #15000.0 #  2000.0 # 10000.0 # 124.8 #122.0 #15000 # 1000000#950.0 #  1000.0 # 1000.0 #   .10 # 100.0 # 150.0 # 25.0 # 0.25  #2.0 # 0.2 #150.0  #900.0 # 5
run_no = 1
print('run no. ', str(run_no))

numpoints = int(500000/1.0)
start_time = time.time()
t = [run_stoptime * float(i) / (numpoints - 1) for i in range(numpoints)]
k = [ 125.19746076906975 , -88.55118446363451 , 40.05572612951999 , -1168.673066963168 , 1060.9952445708216 ]
k = [ 428.9424432188822 , 900.0365399743575 , 1332.3817477383243 , 0.0 , 1073.1009165445982 ]
k = [ 428.94440026698476 , 900.068940365856 , 1332.416104664774 , 0.0 , 1073.1012646758518 ]

ksol = odeint(vf, k, t, atol=abserr, rtol=relerr)
print("no. vf :", vf_counter)
last = numpoints - 1

############# PRINT TO SCREEN ################
V_init = (F / CAP_mem) * (k[0] + k[1] - k[2] - dN_anions)
V = (F / CAP_mem) * (ksol[last][0] + ksol[last][1] - ksol[last][2] - dN_anions)


print("INITIAL CONDITIONS")
print("  Membrane Potential = " + str(V_init) + " mV")
print("\n  Intracellular Anions = " + str(N_anions) + " amol")
print("\n  Ion Concentrations:")
print("    Sodium = " + str(Na_conci_init) + " mM")
print("    Potassium = " + str(K_conci_init) + " mM")
print("    Chloride = " + str(Cl_conci_init) + " mM")
print("\n  Nernst Potentials:")
print("    Sodium = " + str(E_Na(W_init, N_Na_init)) + " mV")
print("    Potassium = " + str(E_K(W_init, N_K_init)) + " mV")
print("    Chloride = " + str(E_Cl(W_init, N_Cl_init)) + " mV")
print("\n  Leak Permeabilities:")
print("    Sodium = " + str(P_Na_L * 1e3) + " micro m3")
print("    Potassium = " + str(P_K_L * 1e3) + " micro m3")
print("    Chloride = " + str(P_Cl_L * 1e3) + " micro m3")
print("    Ratio of Na / K = " + str(P_Na_L / P_K_L))
print("    Ratio of Cl / K = " + str(P_Cl_L / P_K_L))

print("\n CONDITIONS AT THE BEGINNING OF THE RUN")
print('V at beginning of run = ', str(V_init), " mV")
print('k input = ', str(k))
print(" Operational area =  " + str(calculate_operA(k[4],0)))
print("    insidol concentration = " + str(mii_conc(k[3], k[4])) + " mM")

print("\n  Change in number of intracellular moles from initial values and conc at beginning of run:")
print("    Sodium = " + str(k[0]) + " amol, conc = " +
      str((Na_conci_init * W_init + k[0]) / k[4]) + " mM")
print("    Potassium = " + str(k[1]) + " amol, conc = " +
      str((K_conci_init * W_init + k[1]) / k[4]) + " mM")
print("    Chloride = " + str(k[2]) + " amol, conc = " +
      str((Cl_conci_init * W_init + k[2]) / k[4]) + " mM")
print("    impermeant anion concentration = " + str((N_anions + dN_anions) / k[4]) + " mM")
print("    insidol concentration = " + str(mii_conc(k[3], k[4])) + " mM")

print("total internal solute concentration = " + str(
    (N_anions + dN_anions) / k[4] + Na_conc(k[4], k[0])
    + K_conc(k[4], k[1]) + Cl_conc(k[4], k[2]) + mii_conc(k[3], k[4])) + " mM")
print("difference between cation and anion conc = " + str(
    -(N_anions + dN_anions) / k[4] + Na_conc(k[4], k[0])
    + K_conc(k[4], k[1]) - Cl_conc(k[4], k[2])) + " mM")
#print(" Net intracellular charge = " + str(k[0] + k[1] - k[2]) + " amol")


print("\n  Nernst Potentials:")
print("    Sodium = " + str(E_Na(k[4], k[0])) + " mV")
print("    Potassium = " + str(E_K(k[4], k[1])) + " mV")
print("    Chloride = " + str(E_Cl(k[4], k[2])) + " mV")

print("\nCONDITIONS AT THE END OF THE RUN for Qpump =", str(Q_pump), "pA \n")
print("  LENGTH OF RUN = " + str(run_stoptime) + " seconds")
print("\n  Membrane potential = " + str(V) + " mV")
print("  Operational area =  " + str(calculate_operA(ksol[last][4],run_stoptime)))
print("  Perfect sphere area = " + str(Perfect_Sphere_SurfaceArea(ksol[last][4])))
print("  Nflat = ", str(calculate_num_flattened(ksol[last][4])))
# calculated from formula
Nflatlast = (Perfect_Sphere_SurfaceArea(ksol[last][4])-SOA) // IA + 3  
print("  Nflatlast = ", str(Nflatlast))

print("  Maximum number of flattened invaginations = ", str(Nflatmax))
print("  Maximum operational area = ", str(OpAmax))


print("\n  Change in number of intracellular moles from initial values and final conc:")
print("    Sodium = " + str(ksol[last][ 0]) + " amol, conc = " +
      str((Na_conci_init * W_init + ksol[last][ 0]) / ksol[last][4]) + " mM")
print("    Potassium = " + str(ksol[last][1]) + " amol, conc = " +
      str((K_conci_init * W_init + ksol[last][1]) / ksol[last][4]) + " mM")
print("    Chloride = " + str(ksol[last][2]) + " amol, conc = " +
      str((Cl_conci_init * W_init + ksol[last][2]) / ksol[last][4]) + " mM")
print("    impermeant anion concentration = " + str((N_anions + dN_anions) / ksol[last][4]) + " mM")
print("    insidol concentration = " + str(mii_conc(ksol[last][3], ksol[last][4])) + " mM")
print("   Remaining insidol = " + str(N_miit(ksol[last][3])) + " amol")

print("total internal solute concentration = " + str(
    (N_anions + dN_anions) / ksol[last][4] + Na_conc(ksol[last][4], ksol[last][0])
    + K_conc(ksol[last][4], ksol[last][1]) + Cl_conc(ksol[last][4], ksol[last][2])+mii_conc(ksol[last][3], ksol[last][4])) + " mM")
print("difference between cation and anion conc = " + str(
    -(N_anions + dN_anions) / ksol[last][4] + Na_conc(ksol[last][4], ksol[last][0])
    + K_conc(ksol[last][4], ksol[last][1]) - Cl_conc(ksol[last][4], ksol[last][2])) + " mM")
#print(" Net intracellular charge = " + str(ksol[last][0] + ksol[last][1] - ksol[last][2]) + " amol")

print("\n  Nernst Potentials:")
print("    Sodium = " + str(E_Na(ksol[last][4], ksol[last][0])) + " mV")
print("    Potassium = " + str(E_K(ksol[last][4], ksol[last][1])) + " mV")
print("    Chloride = " + str(E_Cl(ksol[last][4], ksol[last][2])) + " mV")
print("\n  Cell Volume = " + str(ksol[last][4]) + " um^3")

print("\n  Ion Currents:")

INaL = I_Na_L(V, ksol[last][0], ksol[last][4], t)
INapump = 3 * I_pump(ksol[last][0], ksol[last][4], t)
print("    Na leak current = " + str(INaL) + " pA")
print("    Na pump current = " + str(INapump) + " pA")
I_Naf = I_Na_tot(V, ksol[last][0], ksol[last][4],t)
print("    TOTAL sodium current = " + str(I_Naf) + " pA")

IKL = I_K_L(V, ksol[last][1], ksol[last][4], t)
IKco = F * J_KCl(ksol[last][1], ksol[last][2], ksol[last][4])
IKpump = - 2.0 * I_pump(ksol[last][0], ksol[last][4], t)
print("    K leak current = " + str(IKL) + " pA")
print("    K pump current = " + str(IKpump) + " pA")
print("    K exchanger current = " + str(IKco) + " pA")

I_Kf = I_K_tot(V, ksol[last][0], ksol[last][1], ksol[last][2], ksol[last][4],t)
print("    TOTAL potassium current = " + str(I_Kf) + " pA")

IClL = I_Cl_L(V, ksol[last][2], ksol[last][4], t)
IClco = - F * J_KCl(ksol[last][1], ksol[last][2], ksol[last][4])
print("\n    Cl leak current = " + str(IClL) + " pA")
print("    Cl exchanger current = " + str(IClco) + " pA")


I_Clf = I_Cl_tot(V, ksol[last][1], ksol[last][2], ksol[last][4],t)
print("    TOTAL chloride current = " + str(I_Clf) + " pA")

Itotal = I_Naf + I_Kf + I_Clf
print("\n  The current for all ions is " + str(Itotal) + " pA")
print("\n  The ATP consumption / s is " + str(ATPase_current(ksol[last][0], ksol[last][4],t)) + " amol/s")
print("\n-----------------------------------------------------------")

# print("Cell Rupture Status : " + str(Rupture))



print('   k input = ', str(k))
print("\n  This run took " + str(time.time() - start_time) + " seconds to finish")

print('\nFINAL VARIABLES FOR KSOL:')
print('k = [', str(ksol[last][0]), ',', str(ksol[last][1]), ',', str(ksol[last][2]), ',', str(ksol[last][3]), ',',
      str(ksol[last][4]), ']')

print("\n-----------------------------------------------------------\n")

operA_values = []  # List to store values
print("final operational area = " +str( calculate_operA(ksol[last][4],run_stoptime))+" um2" + ", " 
      + "Perfect sphere area = " + str(Perfect_Sphere_SurfaceArea(ksol[last][4]))+ " um2")
print(" difference between the two = " + str(calculate_operA(ksol[last][4],run_stoptime)-Perfect_Sphere_SurfaceArea(ksol[last][4])) + " um2")

print("   Remaining insidol = " + str(N_miit(ksol[last][3])) + " amol")

############# GRAPH LISTS ################

V = (F / CAP_mem) * (ksol[:, 0] + ksol[:, 1] - ksol[:, 2] - dN_anions)



I_Na_list = []
for i in range(0, numpoints, 10):
    I_Na_list.append(I_Na_tot(V[i], ksol[i][0], ksol[i][4],t))


I_Na_L_list = []
for i in range(0, numpoints, 10):
    I_Na_L_list.append(I_Na_L(V[i], ksol[i][0], ksol[i][4], t))

I_K_list = []
for i in range(0, numpoints, 10): 
    I_K_list.append(I_K_tot(V[i], ksol[i][0], ksol[i][1], ksol[i][2],
                            ksol[i][4],t))

I_Cl_list = []
for i in range(0, numpoints, 10): 
    I_Cl_list.append(I_Cl_tot(V[i], ksol[i][1], ksol[i][2], ksol[i][4],t))

I_total_list = []
for i in range(0, numpoints, 10):  
    I_total_list.append(I_Na_tot(V[i], ksol[i][0], ksol[i][4],t)
                        + I_K_tot(V[i], ksol[i][0], ksol[i][1], ksol[i][2], ksol[i][4],t)
                        + I_Cl_tot(V[i], ksol[i][1], ksol[i][2], ksol[i][4],t))
OperA_list = []
for i in range(0,numpoints,10):
    OperA_list.append(calculate_operA(ksol[i][4],[i]))
    
W_list = []
for i in range(0,numpoints,10):
    W_list.append(ksol[i][4])
    
OpAmax = max(OperA_list)
Time_OpAmax = OperA_list.index(max(OperA_list))*run_stoptime*10/(numpoints-1)
print("  Maximum operational area = ", str(OpAmax), "micro m2") 
print("  time max operational area = ", str(Time_OpAmax), "s")  
Wmax = max(ksol[:,4])
Time_Wmax = W_list.index(max(W_list))*run_stoptime*10/(numpoints-1)
print("  Maximum volume = ", str(Wmax), "micro m3") 
print("  time max volume = ", str(Time_Wmax), "s")      



Nflat_list = []
for i in range(0,numpoints,10):
    Nflat_list.append(calculate_num_flattened(ksol[i][4]))

perfect_sphere= []
for i in range(0,numpoints,10):
    perfect_sphere.append(Perfect_Sphere_SurfaceArea(ksol[i][4]))

area_diff = []
for i in range(0,numpoints,10):
    #area_diff.append(calculate_operA(ksol[i][4],[i])-Perfect_Sphere_SurfaceArea(ksol[i][4])+500.0)
    area_diff.append(calculate_operA(ksol[i][4],[i])-Perfect_Sphere_SurfaceArea(ksol[i][4]))

  
Miiconc = []
for i in range(0,numpoints,10):
    Miiconc.append(mii_conc(ksol[i,3],ksol[i,4]))
    
mii_list = []
for i in range(0, numpoints, 10):
    mii_list.append(mii_flux2(ksol[i][3], ksol[i][4]))
    
Nmii = []
for i in range(0,numpoints,10):
    Nmii.append(N_miit(ksol[i,3]))

ATP_list = []
for i in range(0, numpoints, 10):
    ATP_list.append(ATPase_current(ksol[i][0], ksol[i][4],t))
    

numpoints2 = int(numpoints/10) -1  
  
fo = open("neg Vol and SA" + "_" + str(run_stoptime) + "s_" + str(run_no) + ".txt", "w")
for i in range(0,numpoints2):
        fo.write(str(t[i]*10) + "," +  str(W_list[i]) + "," +  str(OperA_list[i]) + "," 
                 +  str(perfect_sphere[i]) + ","+ str(area_diff[i]) + ","+ str(Nflat_list[i])  +"\n")
fo.close
   
f1 = open("neg insidol data" + "_" + str(run_stoptime) + "s_" + str(run_no) + ".txt", "w")
for i in range(0,numpoints2):
        f1.write(str(t[i]*10) + "," +  str(mii_list[i]) + "," +  str(Nmii[i]) + "," 
                 +  str(Miiconc[i])  + "\n")
f1.close

f1.close
f2 = open("neg perm ion" + "_" + str(run_stoptime) + "s_" + str(run_no) + ".txt", "w")
for i in range(0,numpoints,10):
    f2.write(str(t[i]) + "," +  str((Na_conci_init*W_init + ksol[i,0])/ksol[i,4])  + "," + 
                str((K_conci_init*W_init + ksol[i,1])/ksol[i,4]) 
                + "," + str((Cl_conci_init*W_init + ksol[i,2])/ksol[i,4]) + "\n")
f2.close

#Ion Currents
f3 = open("neg currents_" +  str(run_stoptime) + "s_" + str(run_no) + ".txt", "w")
for i in range(numpoints2):
        f3.write(str(t[i]*10) + "," +  str(I_Na_list[i]) + "," +  str(I_K_list[i]) + "," +  str(I_Cl_list[i]) + "," 
                 +  str(I_total_list[i])+ "," +  str(ATP_list[i]) + "\n")
f3.close

fs = open("Mem_Strain" + "_" + str(run_stoptime) + "s_" + str(run_no) + ".txt", "w")
for i in range(0,numpoints,10):
        fs.write(str(t[i]) + "," +str(membranestrain(ksol[i,4])) + "\n")
fs.close

V_list = []
for i in range(0, numpoints, 10):
    V_list.append((F / CAP_mem) * (ksol[i, 0] + ksol[i, 1] - ksol[i, 2] - dN_anions))
    
fv = open("neg Vm" + "_" + str(run_stoptime) + "s_" + str(run_no) + ".txt", "w")
for i in range(0,numpoints2):
    fv.write(str(t[i]*10) + "," +  str(V_list[i]) + "\n")
fv.close

plt.figure("Volume")
plt.title('Volume')
plt.plot(t, ksol[:, 4])
plt.xlabel('Time (s)')
plt.ylabel('Volume (micro m3)')

# Adjust t to match the length of mii_list and mii_conc
t_reduced = t[::10]  # This takes every 10th element from t to match the size of mii_list

# Now plot using the reduced t and mii_list


plt.figure("Operational Area and Perfect Sphere")
plt.title('Operational Area and Perfect Sphere')
plt.plot(t_reduced, OperA_list,label='Operational area', color='blue')
plt.plot(t_reduced, perfect_sphere,label='Perfect sphere area', color='red')
#plt.plot(t_reduced, area_diff, label ='diff area + 500', color='green')
plt.xlabel("Time (s)")
plt.ylabel("Area")
plt.legend(loc="upper right")
#plt.xlim([0,3000])

plt.figure("Differential Area")
#plt.title('Operational area, area diff +500')
plt.title('area diff = OpA - PSA')
#plt.plot(t_reduced, area_diff, label ='diff area + 500', color='blue')
plt.plot(t_reduced, area_diff, label ='diff area', color='blue')
#plt.plot(t_reduced, perfect_sphere,label='Perfect sphere area', color='red')
#plt.plot(t_reduced, OperA_list,label='Operational area', color='blue')
plt.xlabel("Time (s)")
plt.ylabel("Area")
plt.legend(loc="lower right")
#plt.xlim([0,3000])
#plt.xlim([6300, 6400])

plt.figure("# of flattened quantas")
plt.title('# of flattened quantas')
plt.plot(t_reduced, Nflat_list)
plt.xlabel("time (s)")
plt.ylabel("number")
#plt.xlim([0,3000])

plt.figure("Myo-inositol Plot")
plt.title('Myo-inositol flux')
plt.plot(t_reduced, mii_list)
plt.xlabel("Time (s)")
plt.ylabel("Myo-inositol flux")
"""
plt.figure("Myo-inositol Plot")
plt.title('Myo-inositol flux')
plt.plot(t_reduced, mii_list)
plt.xlabel("Time (s)")
plt.ylabel("Myo-inositol flux")
plt.xlim([100, 200])
"""
plt.figure("Insidol Plot")
plt.title('Insidol number of moles')
plt.plot(t_reduced, Nmii)
plt.xlabel("Time (s)")
plt.ylabel("Insidol")

plt.figure("Myo-conc Plot")
plt.title('Myo-conc')
plt.plot(t_reduced, Miiconc)
plt.xlabel("Time (s)")
plt.ylabel("Myo conc")

"""

plt.figure("Membrane Potential")
plt.title('Membrane Potential')
plt.plot(t, V, label="Vm")
plt.legend(loc="center right")
plt.xlabel('Time (s)')
plt.ylabel('Membrane Potential (mV)')









plt.figure("Operational Area and Perfect Sphere")
plt.title('Operational Area and Perfect Sphere')
plt.plot(t_reduced, OperA_list,label='Operational Area', color='blue')
plt.xlabel("Time (s)")
plt.ylabel("Area")
plt.xlim([180, 190])





plt.figure("# of flattened quantas 2")
plt.title('# of flattened quantas')
plt.plot(t_reduced, Nflat_list)
plt.xlabel("time (s)")
plt.ylabel("number")
plt.xlim([50, 150])
"""
