.. _methods_recoil:

==================
Recoil Production
==================

.. currentmodule:: openmc

When :attr:`Settings.recoil_production` is enabled, supported
continuous-energy neutron reactions create the residual nucleus left by the
reaction as a secondary particle. OpenMC can also create emitted protons,
deuterons, tritons, helium-3 nuclei, and alpha particles. A
:class:`ParticleProductionFilter` can score their production as a function of
particle type and energy to obtain primary knock-on atom (PKA) and
gas-production spectra.

Recoil production has three complementary parts:

1. When processed nuclear data supply an outgoing neutron, OpenMC uses that
   sample unchanged and obtains the residual momentum by subtraction. This is
   an exact two-body construction for elastic scattering and discrete
   one-neutron levels whose residual remains intact. Continuum and multi-neutron
   reactions require the qualifications described below.
2. When an MT number identifies a discrete two-body charged-particle level,
   energy conservation fixes the light-ion energy. Because its evaluated angle
   is absent from the processed data, OpenMC samples its direction
   isotropically in the center-of-mass frame.
3. When the processed data omit a required product distribution, OpenMC
   reconstructs a physically admissible event. In particular, a fitted
   **surrogate model** supplies the energy and direction of emitted light
   charged particles. Momentum conservation then determines the heavy
   residual.

The surrogate is necessary because the ACE neutron format used by OpenMC
retains neutron and photon distributions but not the evaluated charged-particle
distributions. It is intended to recover useful PKA and light-ion spectra
without adding all ENDF File 6 charged-particle data to OpenMC's HDF5 format.
Its functional form is motivated by statistical nuclear-reaction theory, while
its parameters are fitted to charged-particle distributions read directly from
ENDF evaluations. The model is described in
:ref:`methods_recoil_light_ions`.

These secondary particles are scored but not transported. OpenMC has no
stopping-power model for heavy ions, so it removes them from the secondary bank
after scoring. Bound thermal scattering represented by
:math:`S(\alpha,\beta)` data or NCrystal does not identify a unique free
recoiling nucleus and is outside the present model. Fission fragments are also
excluded.

--------------------
Kinematic Foundation
--------------------

Conservation of momentum
------------------------

Consider a neutron incident on a stationary target nucleus. Target thermal
motion, which requires a different interpretation, is discussed separately in
:ref:`methods_recoil_elastic`. Let
:math:`\mathbf{p}_{n,\mathrm{in}}` be the incident neutron momentum,
:math:`\mathbf{p}_i` the momentum of emitted particle :math:`i`,
:math:`\mathbf{p}_R` the momentum of the residual nucleus, and
:math:`M_R` the ground-state mass of the residual. Momentum conservation
gives

.. math::
    :label: recoil-momentum

    \mathbf{p}_R =
    \mathbf{p}_{n,\mathrm{in}} - \sum_i \mathbf{p}_i .

For the neutron energies considered here, the massive products are
nonrelativistic. In Newtonian mechanics, momentum is :math:`p=mv` and
kinetic energy is :math:`E=mv^2/2`; eliminating the speed :math:`v` gives
:math:`E=p^2/(2m)`. Applying that relation to the residual gives

.. math::
    :label: recoil-energy

    E_R = \frac{|\mathbf{p}_R|^2}{2M_R}.

These equations do not require a particular system of units. Energies, masses,
momenta, and the speed of light :math:`c` must simply be expressed
consistently. OpenMC uses the relativistic relation
:math:`p_\gamma=E_\gamma/c` for photons.

Conservation of charge and nucleon number determines the residual nuclide. Let
:math:`Z_T` and :math:`A_T` denote the atomic number and mass
number of the target, and let :math:`Z_i` and :math:`A_i` denote
those quantities for emitted particle :math:`i`. The incident neutron
adds one nucleon and no charge, so

.. math::
    :label: recoil-identity

    Z_R = Z_T - \sum_i Z_i ,

.. math::

    A_R = A_T + 1 - \sum_i A_i .

Here :math:`Z_R` and :math:`A_R` identify the residual nucleus.
OpenMC represents that nucleus in its ground state.

Energy release and excitation
-----------------------------

Reconstructing a recoil requires knowing how much energy the reaction products
may share. The incident neutron supplies kinetic energy
:math:`E_{\mathrm{in}}`, while conversion between the initial and final rest
masses can release additional energy or consume some of it. The Q value
measures that rest-mass contribution. A positive Q value adds energy to the
products; a negative Q value uses part of the incident energy and gives the
reaction an energy threshold. OpenMC therefore needs Q both to limit sampled
product energies and to decide whether a reconstructed final state is
physically possible. It enters the event energy balance in
:eq:`recoil-budget`.

The ground-state Q value is the rest-mass energy released when the target and
all products are in their ground states. Let :math:`M_T` be the ground-state
target nuclear mass, :math:`m_n` the neutron mass, :math:`M_R` the ground-state
mass of the final residual, and :math:`m_i` the masses of all other final
particles. Mass-energy balance gives

.. math::
    :label: recoil-qm

    Q_M^{(0)} =
    \left(M_T + m_n - M_R - \sum_i m_i\right)c^2 .

The superscript :math:`(0)` distinguishes this ground-state mass difference
from an evaluated Q value that includes target excitation. OpenMC calculates
:eq:`recoil-qm` using tabulated masses based on AME2020 [AME2020]_ when an
evaluated mass-difference Q is unavailable. Bare nuclear masses are used
consistently in this fallback and in the momentum and kinetic-energy formulas.

A metastable target occupies an excited nuclear state. Its excitation energy
:math:`E_T^*` is the energy above the target's ground state and contributes
to the initial energy balance. If the final products are in their ground
states, the energy release is therefore

.. math::

    Q_{\mathrm{available}} = Q_M^{(0)} + E_T^* .

For a reaction that leaves the residual in a specified excited level, some of
this energy remains in the residual. Denoting that level's excitation above
the residual ground state by :math:`E_R^*`, energy conservation gives

.. math::

    Q_{\mathrm{level}} = Q_M^{(0)} + E_T^* - E_R^* .

Thus, a metastable target does not necessarily release its excitation energy
in a reaction. For example, elastic scattering leaves the target in the same
nuclear state, so the initial and final excitation energies cancel and the
Q value is zero.

ENDF File 3 distinguishes the mass-difference value ``QM`` from the reaction
value ``QI`` [ENDF102]_. OpenMC interprets ``QM`` as including the actual
target state's excitation, following the isomer convention described by
Brown et al. [Fete2006]_ and the reported CSEWG consensus [Brown2006]_. Thus,
``QM`` supplies :math:`Q_{\mathrm{available}}` directly. Target excitation
is added only to the ground-state mass fallback :math:`Q_M^{(0)}`.

For a lumped channel (reactions that represent the sum
over all final states, e.g., MT=103), ``QI`` and ``QM`` generally agree. For a
continuum member of a split representation (e.g., MT=649), ``QI`` is an
effective threshold value and can be several MeV below the total energy
release. OpenMC reads ``QM`` from the HDF5 ``q_mass_difference`` attribute
and uses it as :math:`Q_{\mathrm{available}}` whenever present, including zero.
It calculates the mass-derived fallback only when that attribute is absent.
Continuum, lumped, capture, and multiparticle channels use
:math:`Q_{\mathrm{available}}`.

Discrete neutron and charged-particle levels use ``QI``, which already
includes the initial and final excitation energies. Combining its definition
with the evaluated mass-difference Q gives

.. math::

    E_R^* = Q_M^{\mathrm{ENDF}} - Q_I .

Here :math:`Q_M^{\mathrm{ENDF}}` is ``QM`` and :math:`Q_I` is ``QI``.
Using ``QI`` preserves the
evaluated level spacings without an external mass-table adjustment. Target
excitation must not be added to ``QI`` again. During initialization, a
negative inferred residual excitation disables recoil production for that
reaction and produces a warning. A negative value within 1 eV of zero is
treated as rounding of the independently specified Q values; in that case,
the event Q is capped at ``QM``.

For legacy files without ``QM``, a discrete level's ``QI`` is capped at
the mass-derived budget plus target excitation. An excess greater than
0.25 MeV disables that recoil channel with a warning. If the masses are
also unavailable, ``QI`` is used without this check. For other channels,
``QI`` is a last-resort fallback when both ``QM`` and the required masses
are missing, except for residual breakup as described below. None of these
rules changes the evaluated cross sections or sampled neutron kinematics.

For split continuum charged-particle channels (MT=649, 699, 749, 799, and
849), the threshold also identifies the lowest residual excitation included
in that component. Subtracting the threshold energy release from
:math:`Q_{\mathrm{available}}` gives

.. math::
    :label: recoil-continuum-excitation

    E_{R,\min}^* = Q_M^{\mathrm{ENDF}} - Q_I .

Here :math:`Q_M^{\mathrm{ENDF}}` is the evaluated ``QM`` and :math:`Q_I` is
the evaluated ``QI``. OpenMC keeps this minimum excitation in the residual
when sampling the emitted ion. The total energy release follows the
evaluated-Q-first policy above. When ``q_mass_difference`` is absent, the
minimum excitation defaults to zero. A negative inferred value produces an
initialization warning and also uses zero.

OpenMC obtains :math:`E_T^*` from the target's HDF5 ``excitation_energy``
attribute for the mass-derived fallback and the surrogate shape scale.
Files without that attribute use :math:`E_T^*=0` in those calculations.
Evaluated ``QM`` and ``QI`` already account for the target state and are
used directly even when the excitation attribute is absent. The kinematic model
uses ground-state masses for momentum and kinetic-energy calculations and
accounts for excitation through the energy balance.

In the equations that follow, :math:`Q` denotes the event Q value selected by
these rules.

Sequential energy accounting
----------------------------

The total ground-state rest mass of the final particles is

.. math::
    :label: recoil-final-mass

    M_{\mathrm{final}} = M_R + \sum_i m_i ,

where the sum includes every emitted particle with mass. For a stationary
target, the incident neutron and target have total laboratory momentum
:math:`\mathbf{p}_{n,\mathrm{in}}`. The kinetic energy associated with motion of
the final system's center of mass is therefore
:math:`|\mathbf{p}_{n,\mathrm{in}}|^2/(2M_{\mathrm{final}})`. Subtracting that
translational energy from the laboratory energy balance gives the energy
available for relative motion and excitation in the center-of-mass frame:

.. math::
    :label: recoil-u0

    U_0 = E_{\mathrm{in}} + Q
        - \frac{|\mathbf{p}_{n,\mathrm{in}}|^2}
               {2M_{\mathrm{final}}}.

Thus, :math:`U_0` initializes the energy available for recoil reconstruction.
As products are assigned kinetic energies and momenta, OpenMC tracks the
corresponding energy :math:`U` of the system that remains to be divided into
products. If :math:`\mathcal{S}` is the set of products already assigned,
:math:`\mathbf{P}_{\mathrm{rem}}` is the momentum of the remaining system, and
:math:`M_{\mathrm{rem}}` is its total rest mass, the laboratory energy balance
gives

.. math::
    :label: recoil-running-budget

    U = E_{\mathrm{in}} + Q
        - \sum_{i\in\mathcal{S}} E_i
        - \frac{|\mathbf{P}_{\mathrm{rem}}|^2}{2M_{\mathrm{rem}}}.

Before any product is assigned, :math:`\mathcal{S}` is empty,
:math:`\mathbf{P}_{\mathrm{rem}}=\mathbf{p}_{n,\mathrm{in}}`, and
:math:`M_{\mathrm{rem}}=M_{\mathrm{final}}`, so
:eq:`recoil-running-budget` reduces to the definition of :math:`U_0`. Each
subsequent emission reduces :math:`U`, which then determines the maximum
kinetic energy available to the next emitted particle.

After every emitted particle has been assigned, the remaining system is simply
the residual nucleus: the reaction product left after the neutron, photons, or
light ions have departed. OpenMC does not sample its momentum or kinetic energy
independently. Momentum conservation, :eq:`recoil-momentum`, fixes its momentum
:math:`\mathbf{p}_R`; its kinetic energy then follows from :eq:`recoil-energy`
as :math:`E_R=|\mathbf{p}_R|^2/(2M_R)`. OpenMC creates the residual nucleus as a
secondary particle with that energy and direction.

At this final stage,
:math:`\mathbf{P}_{\mathrm{rem}}=\mathbf{p}_R` and
:math:`M_{\mathrm{rem}}=M_R`. Substituting these values into
:eq:`recoil-running-budget` gives the residual excitation energy

.. math::
    :label: recoil-budget

    E_x = E_{\mathrm{in}} + Q - \sum_i E_i - E_R,

where the sum now includes every emitted particle. Thus, :math:`E_x` is simply
the part of the reaction energy not carried as kinetic energy by an emitted
particle or by the residual nucleus. OpenMC uses :math:`E_x` for energy
bookkeeping but does not create an excited nuclear state or simulate its later
decay. Requiring :math:`E_x\geq0` prevents a reconstructed event from assigning
more kinetic energy than the reaction provides. In an exact two-body channel,
the two product kinetic energies exhaust the available energy and
:math:`E_x=0`, apart from numerical roundoff.

This running energy budget is enforced when OpenMC constructs a complete final
state from modeled or independently sampled products, including multiparticle
and capture events. It is not used to reject an evaluated one-neutron-only
sample. In that case, the sampled neutron remains authoritative, and OpenMC
reports its momentum complement using the target mass ratio with which the
outgoing-neutron law was processed.

Maximum emission energy
-----------------------

When OpenMC models an emitted light particle, it must first determine the
largest kinetic energy that the current event can give that particle. This
upper limit prevents the surrogate model from sampling an energy that would
leave too little energy for the remaining products and their recoil.

Suppose a light particle :math:`b` of mass :math:`m_b` is emitted
from a system with current available energy :math:`U` from
:eq:`recoil-running-budget`. Let
:math:`M_{\mathrm{after}}` be the combined mass of everything that remains after
the emission, including products that have not yet been emitted. In the
two-body center-of-mass frame, the emitted particle and remaining system have
equal and opposite momentum :math:`p`. Their kinetic energies are

.. math::

    E_b^{\mathrm{cm}} = \frac{p^2}{2m_b},
    \qquad
    E_{\mathrm{after}}^{\mathrm{cm}} = \frac{p^2}{2M_{\mathrm{after}}}
      = \frac{m_b}{M_{\mathrm{after}}}E_b^{\mathrm{cm}} .

Requiring
:math:`E_b^{\mathrm{cm}}+E_{\mathrm{after}}^{\mathrm{cm}}\leq U` gives

.. math::
    :label: recoil-max-energy

    E_{b,\max} = U\frac{M_{\mathrm{after}}}{m_b+M_{\mathrm{after}}}.

For an exact two-body channel, the emitted particle and residual must use all
of :math:`U`, so OpenMC assigns :math:`E_b^{\mathrm{cm}}=E_{b,\max}`. If the
MT number identifies an excited residual level, the energy needed to populate
that level is already included in the level-specific Q value; no additional
unaccounted excitation remains.

For a continuum or multiparticle channel, the surrogate may sample an energy
below this maximum. After the emission, the internal energy left in the
remaining system is

.. math::

    U_{\mathrm{after}} =
    U - E_b^{\mathrm{cm}}
        \left(1+\frac{m_b}{M_{\mathrm{after}}}\right) \geq 0 .

This energy is not discarded. If another product still needs to be emitted,
:math:`U_{\mathrm{after}}` becomes the value of :math:`U` used to calculate that
product's maximum energy. If no products remain, the remaining system is the
residual nucleus and :math:`U_{\mathrm{after}}` becomes its final bookkeeping
excitation :math:`E_x`. Thus, the maximum-energy equation both bounds each
sample and updates the running energy budget for a sequence of emissions.

-----------------
Reaction Families
-----------------

.. _methods_recoil_elastic:

Elastic scattering
------------------

For elastic scattering, define the momentum transferred from the neutron to the
target as

.. math::
    :label: elastic-momentum-transfer

    \mathbf{q} =
    \mathbf{p}_{n,\mathrm{in}}-\mathbf{p}_{n,\mathrm{out}},

where :math:`\mathbf{p}_{n,\mathrm{out}}` is the sampled outgoing neutron
momentum. OpenMC assigns the recoil direction
:math:`\widehat{\mathbf{q}}` and the stationary-target-equivalent recoil
energy

.. math::
    :label: elastic-target-rest-energy

    E_R = \frac{|\mathbf{q}|^2}{2M_T}.

For a target initially at rest, this is exactly its final kinetic energy. It is
also the momentum-transfer energy conventionally used in PKA and displacement
models.

OpenMC samples target motion in its free-gas and resonance-scattering models.
If the target initially has laboratory momentum :math:`\mathbf{p}_T`,
momentum conservation gives

.. math::

    \mathbf{p}_{T,\mathrm{out}} = \mathbf{p}_T+\mathbf{q}.

Its final laboratory kinetic energy is consequently

.. math::

    E_T^\mathrm{out} =
    \frac{|\mathbf{p}_T+\mathbf{q}|^2}{2M_T},

and its change in laboratory kinetic energy is

.. math::

    \Delta E_T =
    \frac{|\mathbf{q}|^2}{2M_T}
    + \frac{\mathbf{p}_T\mathbin{\cdot}\mathbf{q}}{M_T}.

Neither quantity generally equals :eq:`elastic-target-rest-energy`.
The energy change can even be negative when a neutron gains energy from target
motion. It therefore cannot be used as the nonnegative energy of a produced
PKA. OpenMC reports :eq:`elastic-target-rest-energy`; target motion still
affects it through the sampled outgoing neutron.

One-neutron inelastic scattering
--------------------------------

For discrete inelastic levels (MT=51-90) whose residual does not break up, the
evaluated outgoing-neutron energy and angle specify a two-body final state.
OpenMC obtains the residual momentum
by inserting the sampled neutron in :eq:`recoil-momentum`. This is exact
for the nuclear level and neutron distribution represented by the evaluation.
Momentum from later de-excitation photons is neglected.

Continuum inelastic scattering (MT=91) uses the same momentum balance against
the sampled outgoing neutron. The evaluated distribution is inclusive over
unresolved residual states, so the inferred residual excitation varies from
event to event. OpenMC does not sample an explicit recoil subsection that may
also be stored in the evaluation; it reports the residual implied by momentum
balance against the sampled neutron.

Residual breakup
----------------

An excited residual can decay by emitting nuclear particles, so a discrete
inelastic level does not always lead to an intact recoiling nucleus. The ENDF
``LR`` flag specifies the residual's decay products [ENDF102]_. OpenMC reads
this flag from the reaction's HDF5 ``breakup_flag`` attribute. A missing
attribute or LR=0 uses the intact-residual treatment. LR=31 specifies photon
emission only and uses the same treatment, with de-excitation photon momentum
neglected as described above.

OpenMC supports residual breakup into one light ion and a daughter nucleus:
alpha emission (LR=22), proton emission (LR=28), deuteron emission (LR=32),
triton emission (LR=33), and helion emission (LR=34). For example,
:math:`{}^{7}\mathrm{Li}` splits into a triton and an alpha particle for LR=33.
This model applies to discrete and continuum neutron inelastic reactions
(MT=51--91) whose processed product list
contains a single neutron product with unit yield and no other products.
OpenMC retains that neutron's
sampled energy and direction and reconstructs the two ions from the remaining
energy and momentum. Channels whose processed data also contain photons or
other products are outside the scope of this model. The two daughters are
assumed to be in their ground states; LR identifies the emitted particle but
does not specify the daughter's excitation or the correlated breakup directions.

Let :math:`E_{n,\mathrm{out}}` be the outgoing neutron's kinetic energy and
:math:`\mathbf P=\mathbf p_{n,\mathrm{in}}-\mathbf p_{n,\mathrm{out}}`
the total momentum of the ion pair. The Q value for the complete reaction
uses evaluated ``QM`` when available, otherwise the masses of the final
neutron and two daughters. If both are unavailable, recoil production
is disabled for this channel: ``QI`` describes formation of the intermediate
and cannot supply the complete breakup budget. Denote the
ion masses by :math:`m_b` for the emitted light ion and :math:`m_d` for the
remaining daughter. The pair has laboratory
kinetic energy :math:`E_{\mathrm{in}}+Q_{\mathrm{available}}-E_{n,\mathrm{out}}`.
Subtracting its center-of-mass translational energy gives the energy available
for relative motion, as in :eq:`recoil-running-budget`:

.. math::

    U = E_{\mathrm{in}} + Q_{\mathrm{available}} - E_{n,\mathrm{out}}
        - \frac{|\mathbf P|^2}{2(m_b + m_d)} .

If :math:`U<0`, OpenMC creates neither ion and continues transporting the
sampled neutron. Otherwise, the ions share :math:`U` in the pair's rest frame.
Their equal and opposite momenta give the energy division derived in
:eq:`recoil-max-energy`:

.. math::

    E_b^{\mathrm{cm}} = U\frac{m_d}{m_b+m_d},
    \qquad
    E_d^{\mathrm{cm}} = U\frac{m_b}{m_b+m_d} .

OpenMC samples the emitted ion's direction isotropically in that frame; the daughter
travels in the opposite direction. It then transforms both momenta to the
laboratory frame using the pair velocity
:math:`\mathbf V=\mathbf P/(m_b+m_d)`: the emitted ion gains momentum
:math:`m_b\mathbf V` and the daughter gains :math:`m_d\mathbf V`.
The resulting energies and momenta satisfy the nonrelativistic conservation
equations. The assumed isotropic direction is approximate because the
processed data do not describe the correlated ion directions.

This reconstruction requires ``light_ion_model='statistical'``. OpenMC
classifies the light ion specified by LR as an emitted ion and the remaining
daughter as the final residual. Setting ``emitted_ions=False`` omits the
emitted-ion secondary particle while preserving the reconstructed daughter.
The breakup uses two-body kinematics without the light-ion energy surrogate.
For other explicitly identified
particle-breakup modes, OpenMC issues an initialization warning and creates
no recoil secondary particles for the reaction. Neutron transport continues
with the evaluated outgoing-neutron distribution.

Reactions emitting several neutrons
-----------------------------------

For a reaction such as (n,2n), processed data provide a one-neutron marginal
distribution and an average multiplicity, not a joint distribution for all
neutrons in one event. OpenMC transports one sampled neutron. Its usual
secondary-production treatment duplicates that neutron as needed to reproduce
the expected neutron yield. This preserves the evaluated single-neutron
distribution and expected multiplicity, but the duplicated particles do not
constitute a physically correlated final state.

Recoil reconstruction leaves the transported neutron unchanged and samples
each additional neutron independently from the same evaluated marginal.
Independent samples can request more energy than the reaction provides.
OpenMC therefore accepts an additional neutron only if enough energy remains
for all unmodeled products and for the minimum translational kinetic energy of
the residual system.

Reconstruction fails when the transported neutron is already incompatible with
the energy budget or when no acceptable auxiliary sample is found. In that
case, neutron transport is unchanged and no residual secondary particle is
created, because OpenMC never creates a residual whose nuclide identity assumes
an emitted neutron that was omitted from its momentum balance. Residual
production is therefore slightly lower than the reaction rate. For (n,2n) on
medium-mass nuclides at 14--20 MeV, 0.1--2% of events create no residual,
almost always because the transported neutron alone exhausts the energy budget.
Because the evaluated data do not describe correlations among the emitted
neutrons, the reconstructed recoil distribution is approximate.

Radiative capture
-----------------

For radiative capture, momentum conservation gives

.. math::

    \mathbf{p}_R =
    \mathbf{p}_{n,\mathrm{in}}-\sum_k\mathbf{p}_{\gamma,k},

where :math:`\mathbf{p}_{\gamma,k}` is the momentum of emitted photon :math:`k`.
Processed reaction data provide inclusive photon distributions and average
yields, not the event-by-event joint distribution of a cascade. OpenMC converts
each yield to a stochastic integer multiplicity and samples photon energies and
directions independently. A common scale factor is then applied to the sampled
photon energies so that

.. math::

    \sum_k E_{\gamma,k}+E_R=E_{\mathrm{in}}+Q .

This procedure preserves the sampled multiplicity and enforces energy and
momentum conservation. It is exact for a fully specified single-photon final
state. A multiphoton recoil spectrum remains model dependent because the
processed data do not supply the correlations between photons in a physical
de-excitation cascade. Energy and momentum conservation alone do not recover
those correlations or establish a sequence of nuclear transitions.

Which absorption reaction occurred is not otherwise needed for neutron
transport. OpenMC samples it, consuming one random number, only when recoil
production is enabled. With analog absorption, the sampled MT is also assigned
to the event, so a :class:`ReactionFilter` resolves (n,gamma), (n,p),
(n,alpha), and fission absorptions. With recoil production disabled, analog
absorption events keep the generic MT=101, or the sampled fission MT when the
collision banked fission sites. Enabling recoil production therefore changes
what a reaction filter reports for absorption events.

With survival biasing, OpenMC creates the implicit nonfission absorption
secondary with the corresponding absorbed weight and then continues the
neutron to a scattering event. A :class:`ReactionFilter` consequently
reports the scattering MT rather than the implicit absorption MT. Use analog
absorption (``settings.survival_biasing = False``) for reaction-resolved
absorption PKA tallies.

.. _methods_recoil_light_ions:

Light charged particles: fitted surrogate model
------------------------------------------------

Purpose and scope
~~~~~~~~~~~~~~~~~

ACE-derived neutron libraries do not contain the evaluated energy-angle
distributions of emitted protons, deuterons, tritons, helium-3 nuclei, or alpha
particles. OpenMC therefore cannot sample these products directly even though
the original ENDF evaluation may describe them in File 6. The light-ion model is
explicitly a surrogate for those missing distributions. The surrogate has two
goals:

- reproduce the broad energy and angular trends in evaluated charged-particle
  distributions with a small, evaluation-independent set of coefficients; and
- produce a complete final state that satisfies charge, nucleon-number, energy,
  and momentum conservation event by event.

The model is not a replacement for an optical-model, Hauser-Feshbach, exciton,
or direct-reaction calculation. It uses compact, physically motivated
functional forms whose fixed coefficients were fitted to evaluated ENDF
charged-particle distributions.

A summed reaction can also identify a single final nuclear state. OpenMC
uses two-body kinematics for MT=103--107 when the exit channel contains one
ion and an intact He4 or He6 residual, with no photon products in the processed
reaction and no indicated residual decay (``LR`` absent or zero). Neither
nucleus has a particle-bound excited state [Tilley1992]_ [Tilley2002]_. Within
this nonradiative model, the residual therefore remains in its ground state
and the ion receives the maximum energy from :eq:`recoil-max-energy`.
This covers Li6(n,t)He4 and Li6(n,p)He6 without requiring charged-particle laws
in the processed library. The set of residuals is deliberately limited to
these two documented cases. Other summed channels retain the surrogate.

When several products are missing, OpenMC emits them sequentially in the rest
frame of the undecayed system. The transported neutron, if present, is used
first because its evaluated sample must remain unchanged. The missing products
are then placed in random order so that the algorithm does not systematically
give the first product more of the available energy. Each accepted emission
reduces the internal energy according to :eq:`recoil-max-energy`.

Energy distribution
~~~~~~~~~~~~~~~~~~~

Statistical particle-emission theory provides a useful framework for
constructing the energy surrogate. In the Weisskopf-Ewing model
[Weisskopf1940]_, the probability of emitting a light ion with center-of-mass
kinetic energy :math:`E` is

.. math::
    :label: recoil-weisskopf

    P(E)\mathop{}\!\mathrm{d}E
    \propto
    E\,\sigma_{\mathrm{inv}}(E)\,\rho_D(E_D^*)
    \mathop{}\!\mathrm{d}E .

Here :math:`E` is the light ion's center-of-mass kinetic energy,
:math:`\sigma_{\mathrm{inv}}(E)` is the cross section for the inverse reaction
in which the ion is absorbed by the daughter, and :math:`\rho_D(E_D^*)` is the
density of daughter states at excitation :math:`E_D^*` immediately after this
emission. The factor :math:`E` follows from phase space and detailed balance in
the Weisskopf-Ewing derivation.

OpenMC does not calculate the inverse cross section or a detailed daughter level
density. Instead, it retains the phase-space factor :math:`E` and uses two
empirical factors: :math:`T_C(E)` represents Coulomb suppression at low energy,
while a power of the energy remaining in the daughter suppresses emission near
the maximum allowed energy. The resulting distribution is

.. math::
    :label: recoil-light-ion

    P(E) \propto
    E\,T_C(E)
    \left(1-\frac{E}{E_{\max}^{\mathrm{shape}}}\right)^\nu ,

with

.. math::

    0\leq E\leq E_{\max}^{\mathrm{event}} .

This expression is a fitted surrogate rather than a complete Weisskopf-Ewing,
Hauser-Feshbach, or pre-equilibrium calculation. No single theory derives its
full form. The physical motivation and role of each empirical factor are
described next.

**Available daughter states and energy limits.** The two maximum energies in
:eq:`recoil-light-ion` serve different purposes.
:math:`E_{\max}^{\mathrm{shape}}` is the two-body maximum for a channel that
emits this ion alone and sets the scale in the power-law factor. OpenMC
calculates this fitted shape scale using the mass-derived Q for that
hypothetical single-ion channel, including any target excitation supplied
in the HDF5 file. That channel can have different products from the actual
reaction, so its shape scale is distinct from the evaluated event budget.
:math:`E_{\max}^{\mathrm{event}}` is calculated from the energy remaining in the
event being reconstructed and is the upper limit on the sampled value of
:math:`E`. OpenMC raises the shape scale to the event limit if necessary,
so the power-law factor remains defined throughout the sampling interval.
For a split continuum component, OpenMC subtracts the minimum excitation
in :eq:`recoil-continuum-excitation` from the remaining internal energy
before applying :eq:`recoil-max-energy`. This truncates and
renormalizes the inclusive surrogate distribution to the allowed residual
states while retaining its fitted shape parameters. The event-specific
maximum can also be lower when another product has already consumed some
of the available energy.

As the emitted ion takes a larger share of the available energy, less excitation
remains in the daughter nucleus and fewer daughter configurations are available.
Uniform-spacing particle-hole models represent this state density as a power of
the remaining excitation energy [Ericson1960]_ [Williams1971]_. For the
single-ion channel, that energy is proportional to
:math:`E_{\max}^{\mathrm{shape}}-E`. Apart from a constant removed by
normalization, the corresponding energy dependence is

.. math::

    \left(E_{\max}^{\mathrm{shape}}-E\right)^\nu
    \propto
    \left(1-\frac{E}{E_{\max}^{\mathrm{shape}}}\right)^\nu .

This factor makes the probability vanish at the maximum energy for the
single-ion channel. The exponent :math:`\nu` controls how quickly the
probability decreases as that maximum is approached.

The power law is not the conventional equilibrium daughter level density used in
a complete Weisskopf-Ewing calculation, and the fitted exponent :math:`\nu`
should not be interpreted as a measured exciton number. Evaluated
charged-particle spectra combine compound, pre-equilibrium, and direct emission
[Koning2012]_; the power law is an empirical way to represent their combined
energy dependence with one coefficient.

**Coulomb suppression.** An inverse reaction involving a charged ion is strongly
suppressed when the ion has insufficient energy to overcome the Coulomb
repulsion from the daughter nucleus. Statistical evaporation models commonly
calculate the inverse-reaction cross section using optical-model transmission
coefficients. A simple barrier model does not reproduce that full calculation,
but it captures the leading low-energy suppression [Alexander1990]_. Quantum
tunneling through a Coulomb potential gives the Gamow dependence
:math:`\exp[-2\pi\eta(E)]` [Gamow1928]_, where the Sommerfeld parameter is

.. math::
    :label: recoil-sommerfeld

    \eta(E) =
    \alpha Z_bZ_D
    \sqrt{\frac{m_{\mathrm{red}}c^2}{2E}} .

In this expression, :math:`\alpha` is the fine-structure constant, :math:`Z_b`
and :math:`Z_D` are the atomic numbers of the ion and daughter, and
:math:`m_b` and :math:`M_D` are their nuclear masses. Their reduced mass is

.. math::

    m_{\mathrm{red}} = \frac{m_bM_D}{m_b+M_D}.

The approximate height of the Coulomb barrier at the touching radius is

.. math::
    :label: recoil-coulomb-barrier

    V_C =
    \frac{\alpha\hbar c\,Z_bZ_D}
         {r_0\left(A_b^{1/3}+A_D^{1/3}\right)} ,

where :math:`A_b` and :math:`A_D` are the ion and daughter mass numbers,
:math:`\hbar` is the reduced Planck constant, and :math:`r_0` is an effective
nuclear-radius coefficient. This expression is the electrostatic potential
energy of charges :math:`Z_be` and :math:`Z_De` separated by the assumed
touching distance :math:`r_0(A_b^{1/3}+A_D^{1/3})`.

OpenMC uses the following smooth, dimensionless approximation to this
suppression:

.. math::
    :label: recoil-barrier

    T_C(E) =
    \left[
      1+\exp\left(2\pi g\,[\eta(E)-\eta(V_C)]\right)
    \right]^{-1}.

The factor :math:`T_C(E)` equals one half at :math:`E=V_C`, suppresses emission
below the barrier, and increases above it toward its high-energy limit. The
dimensionless fitted coefficient :math:`g` adjusts the strength of the idealized
Coulomb exponent to account empirically for effects omitted by a one-dimensional
barrier. Thus, :eq:`recoil-barrier` is inspired by WKB tunneling but is not an
optical-model transmission coefficient.

At very low energy, the exponential argument can exceed the floating-point range
even though ratios of probabilities remain meaningful. The implementation
therefore calculates :math:`\ln T_C` directly using a numerically stable
evaluation of :math:`\ln(1+\exp x)`. This avoids artificially flattening the
sub-barrier spectrum.

Energy-model parameters
~~~~~~~~~~~~~~~~~~~~~~~

The parameter values used by transport are

.. list-table::
   :header-rows: 1
   :widths: 15 20 65

   * - Parameter
     - Value
     - Role
   * - :math:`r_0`
     - 1.43163970 fm
     - Effective radius in :eq:`recoil-coulomb-barrier`
   * - :math:`g`
     - 0.45709436
     - Scale on the WKB-inspired exponent
   * - :math:`\nu`
     - 1.12661746
     - Exponent of the empirical maximum-energy factor

Angular distribution
~~~~~~~~~~~~~~~~~~~~

Continuum light-ion directions use the Kalbach-Mann distribution
[Kalbach1988]_,

.. math::
    :label: recoil-kalbach

    f(\mu) =
    \frac{a}{2\sinh a}
    \left[
      \cosh(a\mu)+r\sinh(a\mu)
    \right].

Here :math:`\mu` is the cosine of the center-of-mass emission angle
relative to the incident neutron, :math:`a` controls the overall angular
slope, and :math:`r` is the pre-equilibrium fraction. The even
:math:`\cosh` term describes forward-backward-symmetric emission, while
the odd :math:`\sinh` term introduces forward bias. ENDF File 6 uses this
same functional form for LANG=2 distributions [ENDF102]_.

Let :math:`a_{\mathrm{K88}}` denote the slope calculated from Kalbach's
published 1988 systematics. OpenMC applies one fitted scale factor,

.. math::

    a = s_a a_{\mathrm{K88}}.

For completeness, the implemented Kalbach slope is

.. math::
    :label: recoil-kalbach-slope

    a_{\mathrm{K88}} = 0.04X_1
      + 1.8\times 10^{-6}X_1^3
      + 6.7\times 10^{-7}mX_3^4,

where :math:`m=2` for alpha emission and :math:`m=1` for the other light ions,
and

.. math::

    X_1 = \min(e_a,130)\frac{e_b}{e_a},
    \qquad
    X_3 = \min(e_a,41)\frac{e_b}{e_a}.

All energies in these two expressions are expressed numerically in MeV. The
entrance- and exit-channel energies are

.. math::

    e_a = \epsilon_a + S_a,
    \qquad
    e_b = \epsilon_b + S_b,

.. math::

    \epsilon_a = E_{\mathrm{in}}\frac{A_T}{A_T+1},
    \qquad
    \epsilon_b = E_b^{\mathrm{cm}}\frac{A_D+A_b}{A_D}.

The angular model uses the incident neutron's kinetic energy
:math:`E_{\mathrm{in}}`, including for a metastable target. Target excitation
enters the emission energy limits described above.

Here :math:`S_a` is the separation energy for removing the incident neutron
from the compound nucleus and returning to the target, while :math:`S_b` is the
separation energy for emitting ion :math:`b` and leaving daughter :math:`D`.
OpenMC evaluates both using the liquid-drop expression specified by Kalbach
[Kalbach1988]_. For a compound nucleus :math:`C` and the nucleus :math:`D`
left after one particle is removed,

.. math::
    :label: recoil-kalbach-separation

    \begin{aligned}
    S_b ={}& 15.68(A_C-A_D) \\
          &-28.07\left[
            \frac{(N_C-Z_C)^2}{A_C}
            -\frac{(N_D-Z_D)^2}{A_D}
          \right] \\
          &-18.56\left(A_C^{2/3}-A_D^{2/3}\right) \\
          &+33.22\left[
            \frac{(N_C-Z_C)^2}{A_C^{4/3}}
            -\frac{(N_D-Z_D)^2}{A_D^{4/3}}
          \right] \\
          &-0.717\left(
            \frac{Z_C^2}{A_C^{1/3}}
            -\frac{Z_D^2}{A_D^{1/3}}
          \right) \\
          &+1.211\left(
            \frac{Z_C^2}{A_C}
            -\frac{Z_D^2}{A_D}
          \right)-B_b .
    \end{aligned}

The result is in MeV. The symbols :math:`A`, :math:`Z`, and :math:`N=A-Z`
denote mass, proton, and neutron numbers. The correction :math:`B_b` is the
binding energy of the emitted particle,

.. math::

    B_b = \left[Z_bm_p+(A_b-Z_b)m_n-m_b\right]c^2.

For a reaction that ultimately emits several particles, :math:`D` in
:eq:`recoil-kalbach-separation` is the intermediate nucleus after removal of
the one particle whose angular slope is being calculated; it is not necessarily
the final residual nucleus. OpenMC evaluates :math:`B_b` from the same CODATA
bare-particle masses used elsewhere in recoil kinematics.

The processed ACE data do not retain the evaluated :math:`r`, so OpenMC must
supply a surrogate for the balance between symmetric compound emission and
forward-biased pre-equilibrium emission. Fast outgoing particles are more
likely to escape before the nuclear system equilibrates and therefore retain
more memory of the incident-neutron direction. The pre-equilibrium contribution
also generally increases with incident energy [Kalbach1988]_ [Koning2012]_.
These considerations motivate the two energy predictors used below.

Because :math:`r` is a fraction, OpenMC models its log odds,

.. math::

    u = \ln\left(\frac{r}{1-r}\right),

as a linear function of dimensionless reaction variables. Solving this
definition for :math:`r` gives the logistic transformation

.. math::
    :label: recoil-angular-r

    r = \frac{1}{1+\exp(-u)} .

This transformation ensures :math:`0<r<1` for any value of the linear
predictor :math:`u`. OpenMC uses

.. math::

    u = c_0+c_1x
        +c_2\ln\left(1+\frac{E_{\mathrm{in}}}{E_0}\right)

.. math::

    \phantom{u={}}
        +c_3A_D^{-1/3}
        +c_4\frac{N_D-Z_D}{A_D},

where

.. math::

    x = \frac{E_b^{\mathrm{cm}}}
             {E_{\max}^{\mathrm{shape}}},
    \qquad E_0=10\ \mathrm{MeV}.

The outgoing-energy fraction :math:`x` allows the pre-equilibrium fraction to
increase for faster emitted ions. The logarithmic incident-energy term allows
pre-equilibrium emission to become more important as the bombarding energy
rises without making the predictor grow linearly at high energy; the fixed
scale :math:`E_0` makes its argument dimensionless. The remaining terms allow
the trend to vary with the daughter nucleus. Because nuclear radius scales
approximately as :math:`A_D^{1/3}`, :math:`A_D^{-1/3}` supplies an inverse-size
dependence associated with surface emission. The asymmetry
:math:`(N_D-Z_D)/A_D` allows for differences in particle-hole populations and
charged-particle separation energies between neutron-rich and neutron-poor
nuclei. Here :math:`N_D` and :math:`Z_D` are the daughter's neutron and proton
numbers.

The selected predictors encode physically expected trends, but their linear
combination and fitted coefficients are empirical; they are not derived from
Kalbach's theory or an event-specific pre-equilibrium calculation.

The parameter values used by transport are

.. list-table::
   :header-rows: 1
   :widths: 20 20 60

   * - Parameter
     - Value
     - Predictor
   * - :math:`c_0`
     - -8.42909
     - Intercept
   * - :math:`c_1`
     - 4.89255
     - Outgoing-energy fraction
   * - :math:`c_2`
     - 9.85086
     - Incident-energy dependence
   * - :math:`c_3`
     - -7.85305
     - Daughter-size dependence
   * - :math:`c_4`
     - 5.69894
     - Daughter neutron excess
   * - :math:`s_a`
     - 0.99102
     - Multiplier on Kalbach's 1988 slope

The angular surrogate is used only for continuum charged-particle channels.
An MT number in the discrete charged-particle bands (MT=600-849) identifies a
two-body residual level, but its charged-particle angular distribution is also
absent from ACE. OpenMC samples those directions isotropically in the
center-of-mass frame rather than applying a continuum pre-equilibrium model.
The same isotropic prescription applies to the summed single-ion channels
with a ground-state-only residual described above. Two-body energy assignment
does not determine the emission angle; their laboratory energy spectra can
therefore differ from evaluations with anisotropic emission.

Sampling and event completion
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

OpenMC samples the energy distribution by constructing a fixed-grid cumulative
distribution from :eq:`recoil-light-ion` in logarithmic probability space and
inverting it. The number of function evaluations per emitted ion is bounded and
does not depend on how narrow the spectrum is.

After sampling the energy and angle, OpenMC transforms the ion momentum from the
center-of-mass frame to the laboratory frame. The emission is accepted only if
the remaining system can satisfy :eq:`recoil-budget`. Once all emitted particles
have been constructed, :eq:`recoil-momentum` gives the heavy residual. If any
required product cannot be placed within the energy budget, OpenMC creates no
partial residual secondary particle.

Fission
-------

Fission-fragment production is outside the present capability, so a fission
event creates no recoil secondary particles.

-----------
Limitations
-----------

- :math:`S(\alpha,\beta)` and NCrystal thermal-scattering events create no
  recoil secondary particle; only free-gas elastic scattering is supported.
- The residual nucleus is treated as free. Lattice binding and subsequent
  slowing down are not modeled.
- De-excitation photon momentum is neglected except for radiative capture.
- Fission fragments are not produced.
- MT=5 and any other reaction whose exclusive exit channel is unsupported
  create no recoil secondary particle. These reactions may
  contain appreciable charged-particle production in some evaluations.
- Particle-breakup modes outside the supported two-body residual-decay
  model produce no recoil secondary particles. Files without target excitation
  or residual-breakup metadata use zero excitation or an intact residual,
  respectively.
- Multi-neutron and multiparticle final states are reconstructed from
  independently sampled marginal distributions rather than a correlated joint
  distribution.
- An event whose required exit channel cannot be completed creates no recoil
  secondary particle. In the calculations above, this affected only
  multi-neutron reactions, for which 0.1-2% of (n,2n) events were lost.
- The light-ion surrogate omits optical-model transmission coefficients,
  explicit level densities, channel competition, direct-reaction amplitudes,
  and evaluated sequential decay.
- Residual excitation, isomeric state, and subsequent gamma recoil are not
  represented as transported states.
- Neglecting atomic electron binding introduces a reaction-dependent difference
  between the approximate and exact nuclear mass balance. This is small relative
  to the MeV-scale energies considered here but is retained as a model
  limitation.
- Massive-particle kinematics are nonrelativistic. The leading neutron
  correction is approximately :math:`E_{\mathrm{in}}/(2m_nc^2)`, below
  one percent at 14 MeV.
- Only continuous-energy transport produces recoil secondary particles.
  Multigroup mode, including random ray, ignores the setting with a warning.

----------
References
----------

.. [AME2020] M. Wang, W. J. Huang, F. G. Kondev, G. Audi, and S. Naimi,
   "The AME 2020 Atomic Mass Evaluation (II). Tables, Graphs and References,"
   *Chinese Physics C* **45**, 030003 (2021).
   `<https://doi.org/10.1088/1674-1137/abddaf>`_

.. [ENDF102] A. Trkov, M. Herman, and D. A. Brown, eds., *ENDF-6 Formats
   Manual: Data Formats and Procedures for the Evaluated Nuclear Data Files
   ENDF/B-VI, ENDF/B-VII and ENDF/B-VIII*, CSEWG Document ENDF-102,
   BNL-203218-2018-INRE (2018).
   `<https://www.nndc.bnl.gov/endfdocs/ENDF-102-2018.pdf>`_

.. [Fete2006] D. Brown, G. Hedstrom, and T. Hill, *User's Guide to fete:
   From ENDF To ENDL*, UCRL-SM-218496 (2006), Section III.F.1.
   `<https://nuclear.llnl.gov/CNP/fete/userguide.pdf>`_

.. [Brown2006] D. A. Brown, "Q Values in ENDF," UCRL-PRES-225821,
   CSEWG meeting (2006), slide 5.
   `<https://www.nndc.bnl.gov/meetings/csewgusndp2006/Tuesday/CSEWG/dbrown_Q_Value_Wording.pdf>`_

.. [Gamow1928] G. Gamow, "Zur Quantentheorie des Atomkernes,"
   *Zeitschrift für Physik* **51**, 204-212 (1928).
   `<https://doi.org/10.1007/BF01343196>`_

.. [Weisskopf1940] V. F. Weisskopf and D. H. Ewing, "On the Yield of Nuclear
   Reactions with Heavy Elements," *Physical Review* **57**, 472-485 (1940).
   `<https://doi.org/10.1103/PhysRev.57.472>`_

.. [Kalbach1988] C. Kalbach, "Systematics of Continuum Angular Distributions:
   Extensions to Higher Energies," *Physical Review C* **37**, 2350-2370
   (1988). `<https://doi.org/10.1103/PhysRevC.37.2350>`_

.. [Koning2012] A. J. Koning and D. Rochman, "Modern Nuclear Data Evaluation
   with the TALYS Code System," *Nuclear Data Sheets* **113**, 2841-2934
   (2012). `<https://doi.org/10.1016/j.nds.2012.11.002>`_

.. [Alexander1990] J. M. Alexander, M. T. Magda, and S. Landowne, "Inverse
   Reactions and the Statistical Evaporation Model: Ingoing-Wave
   Boundary-Condition and Optical Models," *Physical Review C* **42**,
   1092-1100 (1990). `<https://doi.org/10.1103/PhysRevC.42.1092>`_

.. [Ericson1960] T. Ericson, "The Statistical Model and Nuclear Level
   Densities," *Advances in Physics* **9**, 425-511 (1960).
   `<https://doi.org/10.1080/00018736000101239>`_

.. [Williams1971] F. C. Williams, "Particle-Hole State Density in the Uniform
   Spacing Model," *Nuclear Physics A* **166**, 231-240 (1971).
   `<https://doi.org/10.1016/0375-9474(71)90426-X>`_

.. [Tilley1992] D. R. Tilley, H. R. Weller, and G. M. Hale, "Energy Levels
   of Light Nuclei A = 4," *Nuclear Physics A* **541**, 1-104 (1992),
   Table 4.3. `<https://nucldata.tunl.duke.edu/nucldata/HTML/A=4/04_03_1992.pdf>`_

.. [Tilley2002] D. R. Tilley et al., "Energy Levels of Light Nuclei A = 5,
   6, 7," *Nuclear Physics A* **708**, 3-163 (2002), Table 6.1.
   `<https://nucldata.tunl.duke.edu/nucldata/HTML/A=6/06_01_2002.pdf>`_
