Fatrop CasADi Cookbook
======================

Fatrop is interfaced with CasADi's Opti framework.
This page walks through the key steps of a quadrotor trajectory optimization problem.
The complete code is in `examples/casadi/quadrotor_example.py <https://github.com/meco-group/fatrop/blob/main/examples/casadi/quadrotor_example.py>`_.

1. Dynamics
~~~~~~~~~~~

Define the states, controls and continuous dynamics, and discretize them:

.. code-block:: python

   import casadi as ca
   import numpy as np

   # Rotor and orientation limits
   omega_min, omega_max = 0.0, 600.0
   phi_min, phi_max = -ca.pi / 4, ca.pi / 4
   theta_min, theta_max = -ca.pi / 4, ca.pi / 4

   # States
   x, y, z = ca.MX.sym('x'), ca.MX.sym('y'), ca.MX.sym('z')
   vx, vy, vz = ca.MX.sym('vx'), ca.MX.sym('vy'), ca.MX.sym('vz')
   phi, theta, psi = ca.MX.sym('phi'), ca.MX.sym('theta'), ca.MX.sym('psi')
   p, q, r = ca.MX.sym('p'), ca.MX.sym('q'), ca.MX.sym('r')
   state = ca.vertcat(x, y, z, vx, vy, vz, phi, theta, psi, p, q, r)

   # Controls: rotor speeds
   omega = ca.MX.sym('omega', 4)

   state_dot = ...  # see the full example
   f_dyn = ca.Function('f', [state, omega], [state_dot]).expand()

   K, T = 100, 5.0  # number of time steps, horizon length
   f_intg = ca.Function('f_dyn_discr', [state, omega], [state + T/K*f_dyn(state, omega)]).expand()

.. note::

   Wrap expressions that are reused at every time step in a CasADi function,
   so they are not duplicated in the problem expression graph.

2. Constraints and Objective
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

   # Initial and final states
   x0 = ca.DM.zeros(12)
   xf = ca.DM([5, 5, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0])

   # Path constraints
   f_control = ca.Function('f_control', [state, omega], [ca.vertcat(omega, phi, theta)]).expand()
   lb_control = ca.vertcat(omega_min*ca.DM.ones(4), phi_min, theta_min)
   ub_control = ca.vertcat(omega_max*ca.DM.ones(4), phi_max, theta_max)

   # Stage cost
   f_cost = ca.Function('f_cost', [omega], [ca.sumsqr(omega/omega_max)]).expand()

3. Variables
~~~~~~~~~~~~

Fatrop needs the problem structure.
Define the variables in the order ``x0, u0, x1, u1, ..., x[K-1], u[K-1]``:

.. code-block:: python

   nx = [12 for _ in range(K)]          # states per time step
   nu = [4 for _ in range(K-1)] + [0]   # controls per time step, none at the last one

   opti = ca.Opti()
   x, u = [], []
   for k in range(K):
       x.append(opti.variable(nx[k]))
       u.append(opti.variable(nu[k]))

4. Constraints, Objective and Initial Guess
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Add the constraints in the order
``dynamics_0, path_0, dynamics_1, path_1, ..., dynamics_(K-2), path_(K-2), path_(K-1)``.
``discrete_dynamics``, ``path_constraints``, ``cost`` and ``initial_guess`` are small helpers from the full example.

.. code-block:: python

   ng = []  # path constraints per time step
   for k in range(K):
       if k < K-1:
           opti.subject_to(x[k+1] == discrete_dynamics(u[k], x[k], k))
       ng.append(0)
       for lb, g, ub in path_constraints(u[k], x[k], k):
           ng[-1] += g.nnz()
           opti.subject_to((lb <= g) <= ub)

   opti.minimize(sum(cost(u[k], x[k], k) for k in range(K)))

   for k in range(K):
       u_init, x_init = initial_guess(k)
       opti.set_initial(u[k], u_init)
       opti.set_initial(x[k], x_init)

5. Solve
~~~~~~~~

Pass the structure to Fatrop with manual structure detection:

.. code-block:: python

   opti.solver('fatrop', {
       'structure_detection': 'manual',
       'nx': nx, 'nu': nu, 'ng': ng, 'N': K-1,
       'expand': True})
   sol = opti.solve()

   X_sol = sol.value(ca.horzcat(*x))

The same problem can be solved with Ipopt for reference with ``opti.solver('ipopt')``.

Performance
~~~~~~~~~~~

Expanding Functions
-------------------

``'expand': True`` expands the functions Fatrop evaluates into scalar (SX) expressions.
This usually speeds up evaluation, but can create large expressions with duplicated code
and long compile times with JIT or code generation.

JIT Compilation
---------------

.. code-block:: python

   opti.solver('fatrop', {
       'structure_detection': 'manual',
       'nx': nx, 'nu': nu, 'ng': ng, 'N': K-1,
       'expand': True,
       'jit': True, 'jit_options': {'flags': '-O3'}})

Code Generation
---------------

The whole solver can be wrapped in a CasADi function and generated as C code:

.. code-block:: python

   opti.to_function('quadrotor_ocp', [], [opti.x]).generate('quadrotor_ocp.c', {'with_header': True})

The generated code does not depend on CasADi. Compile it with:

.. code-block:: bash

   gcc -fPIC -shared quadrotor_ocp.c -O3 -o quadrotor_ocp.so -lfatrop -lblasfeo -I<fatrop include> -I<blasfeo include>

The shared library can be loaded back into CasADi with ``ca.external``, or called from C/C++.
See `examples/casadi <https://github.com/meco-group/fatrop/tree/main/examples/casadi>`_.

Further References
~~~~~~~~~~~~~~~~~~

- `Fatrop CasADi demo repository <https://github.com/jgillis/fatrop_demo>`_
- `CasADi website <https://web.casadi.org/>`_
