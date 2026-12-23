# Cellular-ion-homeostasis-PLDmechCD
The PLDmechCD suite is a collection of animal cell ion homeostasis models in which the life-sustaining Pump-Leak/Donnan mechanism operates continually and is modeled by the Charge Difference (CD) approach. The focus: membrane tension regulated cell volume.
All the models are "zero-dimensional" (meaning: membrane properties are uniform and intracellular solute concentrations equilibrate instantaneously when transmembrane solute and water fluxes occur).  In all cases, transmembrane ion fluxes are electro-diffusive (not ohmic), so ion flux equations have permeability coefficients (not conductances). 

In https://modeldb.science/2041697 (Excitable cell ion homeostasis: the Pump-Leak/Donnan mechanism) four variant ion homeostasis models for excitable cells are available (presented in Morris CE, Wheeler JJ, Joos B. The Donnan-dominated resting state of skeletal muscle fibers contributes to resilience and longevity in dystrophic fibers. J Gen Physiol. 2022, 154:e202112914. doi: 10.1085/jgp.202112914). The variants represent skeletal muscle fibers and neurons which differ in their resting permeabilities.


The four models in the current repository are PLDmechCD codes for non-excitable cell variants responding to osmotic perturbations described in BioRxiv manuscript entitled "Cellular ion homeostasis: modeling the autonomous regulation of cell volume and membrane tension"(doi.org/10.64898/2026.12.16.774561). They represent a "biophysical toy" cell intended to illustrate how the AUTONOMOUS REGULATION of cell volume, of membrane tension and of cell surface area is made possible by the continuous operation of the Pump-Leak/Donnan process (ion homeostasis).  The toy cells are exposed to hypo-osmotic shocks that, without regulatory intervention, would cause lethal swelling (rupture).  In the toy variants, swelling-induced elevation of membrane tension recruits the various normally-quiescent machinery with which they are furnished. CD approach modeling provides simultaneous trajectories for all system elements. These dynamics show how, autonomously, the P-L/D mechanism, interacting with the tension-recruited elements, enable the osmo-perturbed toy P-L/D systems to converge safely to regulated steady-states.

Model i-    IT-CDplain  (the control)

Model ii -  IT-CDtsiu    (autonomous Regulatory Volume Decrease)

Model iii - IT-CDtsSAR  (rudimentary membrane tension homeostasis)

Model iv - IT-CDtsSAR+coiu  (membrane trafficking based Regulatory Volume Decrease)
