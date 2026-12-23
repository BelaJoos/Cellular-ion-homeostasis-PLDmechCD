 from scipy.integrate import odeint, quad
from math import exp, erf, log, pi
import math
import numpy as np
import time
import matplotlib.pyplot as plt
import random
import sys


######################### Constants & Variables #############################

# Constants used in model #

F = 96.485333  # pColoumb / fmol
R = 8.3144598  # pColoumb * mV / (K * fmol)
T = 310  # Kelvins
SOA =483.6  # 483#480#450#490            #Starting Cell Operational Area
IA = 3  # Invagination Total Capable Surface Area Addition
Rupture = False  # Cell Membrane Status
OA_reset = False
OperTime = []
OperTime.append(0)

mii = 25 #initial intracellular myo-inositol concentration
mie = 0 # fixed extracellular myo-inositol concentration
mae = 40 #initial extracellular mannitol concentration

Pmi= 20.0 #10.0 #* 5# 2e-20 #The permeability of the myo-inositol specific channels


# Parameters used in model #

C = 20					#pColoumb / mV 	Membrane Capacitance
P_Na_T = 0 #800e-3				#um^3 / s		maximal transient sodium permeability
P_Na_L = 2.0e-3 * 0.815 #0.79#0.75 #1.6#0.95 #0.78 #2e-3				#um^3 / s		leak sodium permeability
P_K_D = 0 #400e-3					#um^3 / s		maximal delayed rectifier potassium permeability
P_K_L = 20.0e-3				#um^3 / s		leak sodium permeability
P_Cl_G =  0#19.5e-3				#um^3 / s		maximal voltage gated chloride permeability
P_Cl_L = 2.5e-3 				#um^3 / s		leak chlroide permeability
Q_pump = 54.5				#pColoumb / s	Maximal sodium/potassium pump current
U_KCl =  0 #1.3e-3				#fmol / (s * mV)	Potassium Chloride cotransporter strength
Na_conce = 142##5#10#5		#fmol / um^3		Extracellular bath sodium concentration
K_conce = 3 				#fmol / um^3		Extracellular bath potassium concentration
Cl_conce = 125#10 # 5#10#5# instead of 135.0			#fmol / um^3		Extracellular bath Chloride concentration
L_H2O = 2e-4 #/1000			#um^3 (s bar)	Effective membrane water permeability
S_e = 290 + mae				#fmol / um^3		Total extracellular solute concentration
V_desired = -70.0 #-65.5			#mV				This is the desired starting potential
tau = 252					#s		Time constant for HH Gate exponentials

# Initial Variables #
W_init = 1000.0 # 2000	
Na_conci_init =7.85# 10-1.25 # 21					#fmol / um^3	Initial intracellular sodium concentration
K_conci_init = 144.65# 145.0-1.25 #121					#fmol / um^3	Initial intracellular potassium concentration

N_anions = 143270 #144000 + 3450 - 1500 - 500 + 700 - 250 + 38#288090.0/2.0 # 144.0mM # #296000.0 - 10100.0 #1000.0 *(	Na_conci_init + K_conci_init - Cl_conci_init)#fmol	Intracellular amount of impermeant anions

dN_anions =  0.0 #N_anions - 148.0*2000.0 * 2000.1983108247578/2000.0

# To ensure that V=0 does correspond to a neutral system # MUST TUNE TO EXACTLY W=1000 um^3
Cl_conci_init =152.5- N_anions/W_init #155 - N_anions/W_init #9.55#9#11.0#7.0 #- 2.0 # 3.8					#fmol / um^3	Initial intracellular chloride concentration
# 155 since we want 155 cations and 155 anions

print("N_anions =", str(N_anions))
V_init = V_desired  # (F / C) * (N_Na_init + N_K_init - N_Cl_init - N_anions)		#mV		Initial Membrane Potential
print("dN_anions =", str(dN_anions))
dN_Na_init = 0  # fmol	Initial Change In Intracellular Moles of Sodium
dN_K_init = 0  # fmol	Initial Change In Intracellular Moles of Potassium
dN_Cl_init = 0  # fmol	Initial Change In Intracellular Moles of Chloride

N_Na_init = 0  # fmol			Initial Intracellular Moles of Sodium
N_K_init = 0  # fmol			Initial Intracellular Moles of Potassium
N_Cl_init = 0  # fmol			Initial Intracellular Moles of Chloride
# Lists Used For Creating Graphs #
V_TOTAL = []
t_TOTAL = []
A_change_TOTAL = []
I_Na_TOTAL = []
I_K_TOTAL = []
I_Cl_TOTAL = []
I_total_TOTAL = []
# UPDATES
period = 300  ## STILL NEEDS TO BE ACCURATELY DETERMINED

'''
def invagination_channel():
    if NumFlattened not = 0 then:
        myoinositol_flux = Pmi *
    return 0
'''


osmos = 20 #20

def Osmolyte_conc(t):
    oc=0
    if t==0:
        oc=0
    elif t<=50:
        oc=0
        #OA=490
    elif t>650:
        oc=-osmos #20
    else :
        oc =-osmos #20# -20#-40 #-20*math.sin((2*pi*(t-50))/period)
    return oc #oc #0#-10

def Perfect_Sphere_SurfaceArea(W): 
    AS=((3*W)/(((3*W)/(4*pi))**(1/3)))
    return AS
PSSAI = Perfect_Sphere_SurfaceArea(1000.00417) #W_init )


# Duration of run #

run_stoptime = 1000#  10000.0 #5000.0 #10000 #20000 #1000.0 #20000#1000000#950.0 #  1000.0 # 1000.0 #   .10 # 100.0 # 150.0 # 25.0 # 0.25  #2.0 # 0.2 #150.0  #900.0 # 5
run_no = 2
print('run no. ', str(run_no))
print('Initial Perfect_Sphere_SurfaceArea ', str(PSSAI))

numpoints = 500000
numpoints2 = int(numpoints/10) -1 

start_time = time.time()

t = [run_stoptime*float(i)/(numpoints-1) for i in range(numpoints)]
t2 = [run_stoptime*float(i)/(numpoints-1) for i in range(0,numpoints,10)]




Rupture_time=[]


N_mii=25000
def mii_conc(dN_mii,W):
    return (N_mii+dN_mii)/W


OA=SOA

def Probability_mii(W):
    delta_a = Perfect_Sphere_SurfaceArea(W) - OA
    a = OA
    A=5000 #NEED TO UPDATE THIS IN TERMS OF OA

    
    if delta_a/a >= 0:
        P = (1 / (1+exp((A*((0.02)**2 -(delta_a/a)**2 ))))) 
        
    elif delta_a/a <= 0:
        P = (1 / (1+exp((A*((0.02)**2 + (delta_a/a)**2 )))))
    return P

def mii_flux(dN_mii,W):

    if OA>= Perfect_Sphere_SurfaceArea(W) :
        f=0
    else:
        f=Pmi*Probability_mii(W)*(N_mii+dN_mii)/W
    return f



#SPECIFIC VARIABLES


Cap=C/2000 * OA
#    Cap=C/2000 * OA_func(W,t)#Oper_area(W,OA(W,t),t)


PNAL=P_Na_L/2000 * SOA
PClL=P_Cl_L/2000 * SOA
PKL=P_K_L/2000 * SOA
QP=Q_pump/2000 * SOA



# Inner concentrations #

def Na_conc(W, N_Na):
    return (Na_conci_init*W_init + N_Na)/W

def K_conc(W, N_K):
    return (K_conci_init*W_init + N_K)/W

def Cl_conc(W, N_Cl):
    return (Cl_conci_init*W_init + N_Cl)/W

Na_conc_init = Na_conc(W_init, N_Na_init)
K_conc_init = K_conc(W_init, N_K_init)
Cl_conc_init = Cl_conc(W_init, N_Cl_init)



# Nernst potentials #

def E_Na(W, N_Na):
    return -R*T/F*log(Na_conc(W,N_Na)/Na_conce) 

def E_K(W, N_K):
    return -R*T/F*log(K_conc(W,N_K)/K_conce) 

def E_Cl(W, N_Cl):
    return R*T/F*log(Cl_conc(W,N_Cl)/Cl_conce) 


############################## Currents #######################################


# Sodium Currents #

def I_Na_T(V, N_Na, W):			#Transient Sodium Current (based on a model by Kager et al. (2000))
	x = (F * V) / (R * T)
	return P_Na_T * F * x * ((Na_conc(W, N_Na) - (Na_conce * exp(-x))) / (1 - exp(-x)))

def I_Na_L(V, N_Na, W,t):					#Sodium Leak Current
	x = (F * V) / (R * T)
	return PNAL * F * x * ((Na_conc(W, N_Na) - (Na_conce * exp(-x))) / (1 - exp(-x)))


# Potassium Currents #

def I_K_D(V, N_K, W):				#Delayed Rectifier Potassium Current (Kager et al. (2000))
	x = (F * V) / (R * T)
	return P_K_D * F * x * ((K_conc(W, N_K) - (K_conce * exp(-x))) / (1 - exp(-x)))
	
def I_K_L(V, N_K, W,t):					#Potassium Leak Current
	x = (F * V) / (R * T)
	return PKL * F * x * ((K_conc(W, N_K) - (K_conce * exp(-x))) / (1 - exp(-x)))


# Chloride Currents #

def I_Cl_G(V, N_Cl, W):					#Voltage-gated Chloride Current (fitted to experimental data of Rungta et al. (2015))
	x = (F * V) / (R * T)	
	return (P_Cl_G / (1 + exp(-(V + 10) / 10))) * (F * x) * ((Cl_conc(W, N_Cl)- Cl_conce * exp(x)) / (1 - exp(x)))

def I_Cl_L(V, N_Cl, W,t):					#Chloride Leak Current
	x = (F * V) / (R * T)
	return PClL * F * x * ((Cl_conc(W, N_Cl) - (Cl_conce * exp(x))) / (1 - exp(x)))


# Pump #

def I_pump(N_Na, W,t):					#Sodium/Potassium ATP-ase pump (Hamada et al. (2003))
	x = 0.62 / (1 + (6.7 / Na_conc(W, N_Na))**3)
	y = 0.38 / (1 + (67.6 / Na_conc(W, N_Na))**3)
	return QP * (x + y)


# ATP Current #
ATPperpA = 100./1.6/6.022

def ATP_current(N_Na, W):
    return I_pump(N_Na, W,t) * ATPperpA   # amol/s


# Cotransporter #

def J_KCl(N_K, N_Cl, W):								#Potassium Chloride Flux (Blaesse et al., (2009))
	return 0 #(U_KCl * ((R * T) / F) * log((K_conc(W, N_K) * Cl_conc(W, N_Cl)) / (K_conce * Cl_conce)))

# Total Currents #

def I_Na_tot(V, N_Na, W):
	return (1 - AC) * I_Na_T(V, N_Na, W) + AC * I_Na_T(V, N_Na, W) + I_Na_L(V, N_Na, W,t) + 3 * I_pump(N_Na, W,t)

def I_K_tot(V,N_Na, N_K, N_Cl, W):
	return I_K_D(V, N_K, W) + I_K_L(V, N_K, W,t) - 2 * I_pump(N_Na, W,t) + F * J_KCl(N_K, N_Cl, W) 

def I_Cl_tot(V, N_K, N_Cl, W):
	return I_Cl_G(V, N_Cl, W) + I_Cl_L(V, N_Cl, W,t)- F * J_KCl(N_K, N_Cl, W)
    #return I_Cl_L(V, N_Cl, W)
	


####
def membranestrain(W):
    return (Perfect_Sphere_SurfaceArea(W)-OA)/OA #Perfect_Sphere_SurfaceArea(W)

############# RUN CONDITIONS ################

"""Inject sodium into cell for a short time then return to initial conditions"""




# Strength of Stim #

stim_length =  run_stoptime  # 0.0005# run_stoptime  #4.0#seconds
stim_strength = 0.0 # 1000.0 # 88.0 #86.750 # 86.7 # 476.0/2.0 # 500.0 # 1000.0 # 54.750 # 32.4 # 17.9 # 14.45 # 3000.0  # 300.0 # 190.0 # 200.0 # 96.0 # 100.0 # 10.5 # 20.438		#pA
vshift = 0.0 # 25.0 #9.4 # 15.0 # 6.5 # 8.2 #9.0 # 20.0 # 9.75  #10.0 # 7.5  #8.0 # 15.0 # mV

AC =  0.0 # 0.6 # 0.74  # 1.0 #0.2  #  1.0


# Differential Equations #

def vf(k,t):
	N_Na, N_K, N_Cl,dN_mii, W = k
    
	# OA = Oper_area(W)
	V = (F / Cap) * (N_Na + N_K - N_Cl)

	f = [-(1e3 / F) * (( 1 - AC) * I_Na_T(V, N_Na, W) + I_Na_L(V, N_Na, W, t) +

                      AC * I_Na_T(V, N_Na, W) + 3 * I_pump(N_Na, W,t)),
		  
		-(1e3 / F) * (I_K_D(V, N_K, W) + I_K_L(V, N_K, W,t) - 2 * I_pump(N_Na, W,t)) - 1e3 * J_KCl(N_K, N_Cl, W),
				
        (1e3 / F) * (I_Cl_G(V, N_Cl, W) + I_Cl_L(V, N_Cl, W,t)) - 1e3 * J_KCl(N_K, N_Cl, W),
        
        -mii_flux(dN_mii,W),
        
        L_H2O * R * T * (Na_conc(W, N_Na) + K_conc(W, N_K) + Cl_conc(W, N_Cl) +mii_conc(dN_mii,W)+( N_anions + dN_anions)/W - (S_e + Osmolyte_conc(t)))]
        
		#(L_H2O * R * T * ((Na_conc(W, N_Na) + K_conc(W, N_K) + Cl_conc(W, N_Cl) + N_mii + (N_anions + dN_anions)) / W - (S_e + Osmolyte_conc(t))) )]
			
	return f



# ODE solver parameters #

abserr = 1.0e-10#  e-12
relerr = 1.0e-10#  e-12



k = [ -3.2423488852338833 , 2.1856704206247346 , 2.433486452940408 , 0.0 , 1000.0041721454191 ]
k = [ -3.2423039873936506 , 2.187059519638814 , 2.4334776437429326 , 0.0 , 1000.0041764641696 ]
#k = [ 38.81049576812905 , 89.91059378529653 , 135.68110746268357 , -18070.107271209596 , 1007.0825399148274 ]
#k = [ 38.88443131175411 , 93.1895156933399 , 135.55398012842969 , -18071.90274623234 , 1007.0871530637485 ]
#k = [ 38.88443131175411 , 93.1895156933399 , 135.55398012842969 , -18071.90274623234 , 1007.0871530637485 ]
#k = [ 38.88443131175411 , 93.1895156933399 , 135.55398012842969 , -18071.90274623234 , 1007.0871530637485 ]

#k = [ 38.88443131175411 , 93.1895156933399 , 135.55398012842969 , -18071.90274623234 , 1007.0871530637485 ]


#k = [ 0, 0 , 0 ,20000, 1000]


V_init =(F / Cap * (k[0] + k[1] - k[2] - dN_anions))

ksol = odeint(vf,k,t,atol = abserr, rtol=relerr)

last = numpoints -1

############# PRINT TO SCREEN ################

V = (F / Cap) * (ksol[last,0] + ksol[last,1] - ksol[last,2] - dN_anions)

print("INITIAL CONDITIONS")
print("  Membrane Potential = " + str(V_init) + " mV")
print("  LS = " + str(vshift) + " mV")
print("  Affected Channels = " + str(AC * 100) + "%")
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

print("\nSTIM INFORMATION")
print("  Length of stim = " + str(stim_length) + " seconds")
print("  Strength of stim = " + str(stim_strength) + " pA")
print("-----------------------------------------------------------")

print("CONDITIONS AT THE BEGINNING OF THE RUN")
V_init = (F / Cap) * (k[0] + k[1] - k[2] - dN_anions)

print('   V at beginning of run = ', str(V_init), " mV")

print('   k input = ', str(k))

print("\n  Change in number of intracellular moles from initial values and conc at beginning of run:") 
print("    Sodium = " + str(k[0]) + " amol, conc = " +
      str((Na_conci_init*W_init + k[0])/k[4]) + " mM")
print("    Potassium = " + str(k[1]) + " amol, conc = " +
      str((K_conci_init*W_init + k[1])/k[4]) + " mM")
print("    Chloride = " + str(k[2]) + " amol, conc = " +
      str((Cl_conci_init*W_init + k[2])/k[4]) + " mM")
print("    impermeant anion concentration = " + str((N_anions + dN_anions)/k[4]) + " mM")
print("    Mii = " + str(k[3]) + " amol, conc = " +
      str(mii_conc(k[3], k[4])) + " mM")
print("   total internal solute concentration = " + str((N_anions + dN_anions)/k[4] + Na_conc(k[4],k[0]) + 
                                                     K_conc(k[4],k[1])  + Cl_conc(k[4],k[2]) + mii_conc(k[3],k[4])) +" mM")

print("\n  Nernst Potentials:")
print("    Sodium = " + str(E_Na(k[4], k[0])) + " mV")
print("    Potassium = " + str(E_K(k[4], k[1])) + " mV")
print("    Chloride = " + str(E_Cl(k[4], k[2])) + " mV")


print("\nCONDITIONS AT THE END OF THE RUN for Qpump =", str(Q_pump), "pA \n")
print("  LENGTH OF RUN = " + str(run_stoptime) + " seconds")
print("\n  Membrane potential = " + str(V) + " mV")

print("\n  Change in number of intracellular moles from initial values and final conc:") 
print("    Sodium = " + str(ksol[last,0]) + " amol, conc = " +
      str((Na_conci_init*W_init + ksol[last,0])/ksol[last,4]) + " mM")
print("    Potassium = " + str(ksol[last,1]) + " amol, conc = " +
      str((K_conci_init*W_init + ksol[last,1])/ksol[last,4]) + " mM")
print("    Chloride = " + str(ksol[last,2]) + " amol, conc = " +
      str((Cl_conci_init*W_init + ksol[last,2])/ksol[last,4]) + " mM")
print("    Mii = " + str(ksol[last,3]) + " amol, conc = " +
      str(mii_conc(ksol[last,3], ksol[last,4])) + " mM")
print("    impermeant anion concentration = " + str((N_anions + dN_anions)/ksol[last,4]) + " mM")
print("    Mii concentration = " + str(mii_conc(ksol[last,3],ksol[last,4])) + " mM")
print("    total internal solute concentration = " + str((N_anions + dN_anions)/ksol[last,4] + Na_conc(ksol[last,4], ksol[last,0])
                                                     + K_conc(ksol[last,4], ksol[last,1]) + Cl_conc(ksol[last,4], ksol[last,2]) 
                                                     +mii_conc(ksol[last,3],ksol[last,4]))+" mM")
print("    difference between cation and anion conc = " + str(-(N_anions + dN_anions)/ksol[last,4] + Na_conc(ksol[last,4], ksol[last,0])
                + K_conc(ksol[last,4], ksol[last,1]) - Cl_conc(ksol[last,4], ksol[last,2])) + " mM")
print("    Net intracellular charge = " + str( ksol[last,0] + ksol[last,1] - ksol[last,2]) + " amol")

print("\n  Nernst Potentials:")
print("    Sodium = " + str(E_Na(ksol[last,4], ksol[last,0])) + " mV")
print("    Potassium = " + str(E_K(ksol[last,4], ksol[last,1])) + " mV")
print("    Chloride = " + str(E_Cl(ksol[last,4], ksol[last,2])) + " mV")
print("\n  Cell Volume = " + str(ksol[last,4]) + " um^3")

print("\n  Ion Currents:")
INaT = (1-AC)*I_Na_T(V, ksol[last,0], ksol[last,4])
INaTLS = AC*I_Na_T(V, ksol[last,0], ksol[last,4])
INaL = I_Na_L(V, ksol[last,0], ksol[last,4],t)
INapump = 3 * I_pump(ksol[last,0], ksol[last,4],t)
print("    Na transient current = " +str(INaT) + " pA")
print("    Na transient LS current = " +str(INaTLS) + " pA")
print("    Na leak current = " +str(INaL)+ " pA")
print("    Na pump current = " +str(INapump)+ " pA")
I_Naf = I_Na_tot(V, ksol[last,0], ksol[last,4])
print("    TOTAL sodium current = " + str(I_Naf) + " pA")

IKD = I_K_D(V, ksol[last,1], ksol[last,4])
IKL = I_K_L(V, ksol[last,1], ksol[last,4],t)
IKco = F * J_KCl(ksol[last,1],ksol[last,2], ksol[last,4])
IKpump = - 2.0 * I_pump(ksol[last,0], ksol[last,4],t)
print("\n    K delayed rectifier current = " +str(IKD))
print("    K leak current = " +str(IKL)+ " pA")
print("    K pump current = " +str(IKpump)+ " pA")
print("    K exchanger current = " +str(IKco)+ " pA")

I_Kf = I_K_tot(V, ksol[last,0], ksol[last,1], ksol[last,2], ksol[last,4])
print("    TOTAL potassium current = " + str(I_Kf) + " pA")

IClG = I_Cl_G(V, ksol[last,2], ksol[last,4])  #I_Cl_G(V, N_Cl, W)
IClL = I_Cl_L(V, ksol[last,2], ksol[last,4],t)
IClco = - F * J_KCl(ksol[last,1],ksol[last,2], ksol[last,4])
print("\n    Cl leak current = " +str(IClL)+ " pA")
print("    Cl exchanger current = " +str(IClco)+ " pA")
print("  Voltage gated Cl current = " +str(IClG)+ " pA")


I_Clf = I_Cl_tot(V, ksol[last,1], ksol[last,2], ksol[last,4]) 
print("    TOTAL chloride current = " + str(I_Clf) + " pA")

Itotal = I_Naf + I_Kf +I_Clf
print("\n  The current for all ions is " + str(Itotal) + " pA" )
print("\n  The ATP consumption / s is " + str(ATP_current(ksol[last,0], ksol[last,4])) + " amol/s")
print("\n-----------------------------------------------------------")

#print("Cell Rupture Status : " + str(Rupture))

print('\nFINAL VARIABLES FOR KSOL:')
print ('k = [' , str(ksol[last,0]), ',', str(ksol[last,1]) , ',' , str(ksol[last,2]) , ',' , str(ksol[last,3]) , ',' ,
str(ksol[last,4]), ']') 

print('   k input = ', str(k))
print("\n  This run took " + str(time.time() - start_time) + " seconds to finish")

print("\n-----------------------------------------------------------\n")


# print("Resulting Operational Area : " + str(Oper_area(ksol[last,3])))
# print("Number of Flattened Invaginations : " + str(NumFlattened))
# print("Number of Invaginations : " + str(NumInvaginations))
# print("Perfect Sphere Surface Area Final" + str(Perfect_Sphere_SurfaceArea(ksol[last:,3])))
# print("Rupture Status : " + str(Rupture_Status(ksol[last,3])))




############# GRAPH LISTS ################

V = (F / Cap) * (ksol[:,0] + ksol[:,1] - ksol[:,2] -dN_anions)

fo = open("V_LS_" + str(vshift)+ "_AC_" + str(AC) + "_" + str(stim_strength) + "_" + str(run_stoptime) + "s_" + 
          str(run_no) + ".txt", "w")
for i in range(numpoints):
        fo.write(str(t[i]) + "," +  str(V[i]) + "\n")
fo.close

#############NEED TO UDATE K VALUES BELOW THIS LINE STLL


I_Na_list = []
for i in range(0,numpoints,10):
	I_Na_list.append(I_Na_tot(V[i],ksol[i,0], ksol[i,4]))
I_Na_T_list = []
for i in range(0,numpoints,10):
	I_Na_T_list.append((1-AC)*I_Na_T(V[i], ksol[i,0], ksol[i,4])
    + AC*I_Na_T(V[i], ksol[i,0], ksol[i,4]))

I_Na_L_list = []
for i in range(0,numpoints,10):
	I_Na_L_list.append(I_Na_L(V[i], ksol[i,0], ksol[i,4],t))

I_K_list = []
for i in range(0,numpoints,10): #(numpoints):
	I_K_list.append(I_K_tot(V[i], ksol[i,0], ksol[i,1], ksol[i,2],
                                ksol[i,4]))

I_Cl_list = []
for i in range(0,numpoints,10): #(numpoints):
	I_Cl_list.append(I_Cl_tot(V[i], ksol[i,1], ksol[i,2], ksol[i,4]))

I_total_list = []
for i in range(0,numpoints,10): #(numpoints):
	I_total_list.append(I_Na_tot(V[i], ksol[i,0], ksol[i,4])
	 + I_K_tot(V[i], ksol[i,0], ksol[i,1], ksol[i,2], ksol[i,4])
	 + I_Cl_tot(V[i], ksol[i,1], ksol[i,2], ksol[i,4]))

ATP_list =[]
for i in range(0,numpoints,10):
	ATP_list.append(ATP_current(ksol[i,0], ksol[i,4]))

Prob_list =[]
for i in range(0,numpoints):
	Prob_list.append(Probability_mii(ksol[i,4]))
    
mii_no_list = []
for i in range(0, numpoints,10):
    mii_no_list.append(N_mii + ksol[i,3])

mii_conc_list=[]
for i in range(0,numpoints,10):
	mii_conc_list.append(mii_conc(ksol[i,3],ksol[i,4]))

    
mii_list = []
for i in range(0,numpoints,10):
    mii_list.append(mii_flux(ksol[i,3],ksol[i,4]))
    
mem_strain =[]
for i in range(0,numpoints,10):
    mem_strain.append(membranestrain(ksol[i,4]))
        
fo = open("currents_" +  str(vshift)+ "_AC_" + str(AC) + "_" + str(run_stoptime) + "s_" + str(run_no) + ".txt", "w")
for i in range(numpoints2):
        fo.write(str(t2[i]) + "," +  str(I_Na_list[i]) + "," +  str(I_K_list[i]) + "," +  str(I_Cl_list[i]) + "," + str(mii_list[i]) + "," + str(I_total_list[i]) + "\n")
fo.close
'''
fo = open("Na_currents_" +  str(vshift)+ "_AC_" + str(AC) + "_" + str(run_stoptime) + "s_" + str(run_no) + ".txt", "w")
for i in range(numpoints2):
        fo.write(str(t2[i]) + "," +  str(I_Na_T_list[i]) + "," +  str(I_Na_L_list[i]) + "," +  str(I_Na_list[i]) + "\n")
fo.close

'''
A = pi * ((3 * ksol[:,4]) / (4 * pi))**(2/3)
A_baseline = pi * ((3 * 2000.0) / (4 * pi))**(2/3) #pi * ((3 * k[8]) / (4 * pi))**(2/3)
A_change = (1 + ((A - A_baseline) / A_baseline)) * 100

fs = open("volume_area_change_" + str(vshift)+ "_AC_" + str(AC) + "_" + str(run_stoptime) + "s_" + str(run_no) + ".txt", "w")
for i in range(0,numpoints,10):
        fs.write(str(t[i]) + "," +  str(ksol[i,4]) + "," + str(A_change[i]) + "\n")
fs.close

fs = open("ATP_" + str(vshift)+ "_AC_" + str(AC) + "_" + str(run_stoptime) + "s_" + str(run_no) + ".txt", "w")
for i in range(numpoints2):
        fs.write(str(t2[i]) + "," +  str(ATP_list[i]) + "\n")
fs.close

OA_array = []

fs = open("Perfect_Sphere_SurfaceArea" + "_" + str(run_stoptime) + "s_" + str(run_no) + ".txt", "w")
for i in range(0,numpoints):
        fs.write(str(t[i]) + "," +str(Perfect_Sphere_SurfaceArea(ksol[i,4])) + "\n")

fs.close

fs = open("Mem_Strain" + "_" + str(run_stoptime) + "s_" + str(run_no) + ".txt", "w")
for i in range(0,numpoints):
        fs.write(str(t[i]) + "," +str(membranestrain(ksol[i,4])) + "\n")

fs.close

fs = open("Insidol" + "_" + str(run_stoptime) + "s_" + str(run_no) + ".txt", "w")
for i in range(0,numpoints2):
        fs.write(str(t2[i]) + "," + str(mii_no_list[i]) + "," + str(mii_conc_list[i]) 
                 + "," + str(mii_list[i]) + "\n")

fs.close

fs = open("Prob" + "_" + str(run_stoptime) + "s_" + str(run_no) + ".txt", "w")
for i in range(0,numpoints):
        fs.write(str(t[i]) + "," +str(Probability_mii(ksol[i,4])) + "\n")

fs.close

############# GRAPHS ################
print("Perfect Sphere Surface Area Final" + str(Perfect_Sphere_SurfaceArea(ksol[last:,4])))

#Rupture time ONLY for plain IT-CD
RT = []  # new list of rupture time

threshold = 4/3 * pi * (OA* 1.04 / (4 * pi))**(3/2)
"""
for i in range(len(ksol)):
    if ksol[i,4] > threshold:
        time =t[i]
        RT.append(time)  # put rupture time into the list
"""       
for i in range(len(ksol)):
    if membranestrain(ksol[i,4]) > 0.04:
        time =t[i]
        RT.append(time)  # put rupture time into the list

if RT:
    print("Rupture happens at t =", str(RT[0]))
else:
    print("No rupture")
StrainMax = max(mem_strain)
Time_StrainMax = mem_strain.index(max(mem_strain))*run_stoptime*10/(numpoints-1)
print("Max strain = " + str(StrainMax) + "at time = " + str(Time_StrainMax))


'''
print("Rupture Status : " + str(Rupture_Status(ksol[last,3],OA_list[last],t[last])))
if Rupture_Status(ksol[last,3],OA_list[last],t[last]) == True:
    print("Cell membrane Rupture Occured at t=" + str(Rupture_time) + " seconds")
'''
delta_Na_list=[]
for i in range(0,numpoints,10):
    delta_Na_list.append(((Na_conci_init*W_init + ksol[i,0])/ksol[i,4])-((Na_conci_init*W_init + k[0])/k[4]))
delta_K_list=[]
for i in range(0,numpoints,10):
    delta_K_list.append(((K_conci_init*W_init + ksol[i,1])/ksol[i,4])-((K_conci_init*W_init + k[1])/k[4]))
delta_Cl_list=[]
for i in range(0,numpoints,10):
    delta_Cl_list.append(((Cl_conci_init*W_init + ksol[i,2])/ksol[i,4])-((Cl_conci_init*W_init + k[2])/k[4]))
delta_mii_list=[]
for i in range(0,numpoints,10):
    delta_mii_list.append(mii_conc(ksol[i,3],ksol[i,4])-(mii_conc(k[3], k[4])))

delta_Aconc_list=[]
for i in range(0,numpoints,10):
    delta_Aconc_list.append((N_anions + dN_anions)/ksol[i,4]-(N_anions +dN_anions)/k[4])

fo = open("delta_conc" +  str(vshift)+ "_AC_" + str(AC) + "_" + str(run_stoptime) + "s_" + str(run_no) + ".txt", "w")
for i in range(numpoints2):
         fo.write(str(t2[i]) + "," +  str(delta_Na_list[i]) + "," +  str(delta_K_list[i]) + "," 
                  +  str(delta_Cl_list[i]) + "," + str(delta_Aconc_list[i])+ "," + str(delta_mii_list[i])+"\n")
fo.close   
  
    
perfect_sphere = []
for i in range(0,numpoints):
    perfect_sphere.append(Perfect_Sphere_SurfaceArea(ksol[i,4]))
    
sin_list = []
for i in range(0,numpoints):
    sin_list.append(Osmolyte_conc(t[i]))
    

plt.figure("Membrane Potential")
plt.title('Membrane Potential')
plt.plot(t, V, label = "Vm")
#plt.plot(t,sin_list, label = "[Osm]")
plt.legend(loc= "center right")
plt.xlabel('Time (s)')
plt.ylabel('Membrane Potential (mV)')    



plt.figure("Ion Currents")
plt.title(' Ion Currents')
#plt.plot(t2, I_Na_list, label = "Sodium")
#plt.plot(t2, I_K_list, label = "Potassium")
#plt.plot(t2, I_Cl_list, label = "Chloride")
plt.plot(t2, I_total_list, label = "Total")
plt.legend(loc = 'lower right')
plt.xlabel('Time (s)')
plt.ylabel('Current (pA)')

plt.figure("Osmolyte Oscillation")
plt.title("Osmolyte Oscillation")
plt.plot(t,sin_list)
plt.xlabel('time')
plt.ylabel('Sin Function')


plt.figure("Volume")
plt.title('Volume')
plt.plot(t, ksol[:,4])
plt.xlabel('Time (s)')
plt.ylabel('Volume (micro m3)')

plt.figure("Membrane strain")
plt.title('Membrane strain')
plt.plot(t2,mem_strain)
plt.xlabel("Time (s)")
plt.ylabel("membrane strain")


plt.figure("Myo-inositol Plot")
plt.title('Myo-inositol flux')
plt.plot(t2,mii_list)
plt.xlabel("Time (s)")
plt.ylabel("insidol flux (amol/s)")

plt.figure("Myo-inositol conc Plot")
plt.title('Myo-inositol conc')
plt.plot(t2,mii_conc_list)
plt.xlabel("Time (s)")
plt.ylabel("Myo-inositol conc")



#OA_func(ksol[i,3]
#OperA[1]=490
#OperA[2]=490


plt.figure("Perfect Sphere")
plt.title('Perfect Sphere Surface Area vs Time')
plt.plot(t,perfect_sphere, label='Perfect Sphere Area')
plt.xlabel("Time (s)")
plt.ylabel("Surface Area um^2")

plt.figure("Probability")
plt.title('Probability')
plt.plot(t,Prob_list)
plt.xlabel("Time (s)")
plt.ylabel("Probability")


plt.figure("PLOT 2")
plt.title(' PLOT 2')
plt.plot(t, ksol[:,0], label = "Sodium")
plt.plot(t, ksol[:,1], label = "Potassium")
plt.plot(t, ksol[:,2], label = "Chloride")
#lt.plot(t2, I_total_list, label = "Total")


plt.plot(t, ksol[:,4], label = "Volume")
plt.plot(t2,ATP_list, label = "ATP")
plt.legend(loc = 'lower right')
plt.xlabel('Time (s)')
plt.ylabel('change in # of ions,Volume,ATP Consumption')


plt.show()


