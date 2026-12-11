Getting Started
===============

Fatrop can be used through a low-level C++ interface or through CasADi.
Examples of both are in the `examples <https://github.com/meco-group/fatrop/tree/main/examples>`_ directory.

Low-level Interface
-------------------

The low-level interface is for power users who want:

- minimal overhead and maximal performance
- full flexibility over function evaluations, derivatives and problem structure
- to interface Fatrop from another framework

Coding agents handle the low-level interface well.

It comes in two levels:

- **Problem level**: implement ``OcpAbstract`` (`ocp_abstract.hpp <https://github.com/meco-group/fatrop/blob/main/include/fatrop/ocp/ocp_abstract.hpp>`_) with the stage-wise dynamics, constraints and cost. Fatrop assembles the NLP.
  See `ocp_impl_example.cpp <https://github.com/meco-group/fatrop/blob/main/examples/ocp/ocp_impl_example.cpp>`_, or `ocp_impl_example_static.cpp <https://github.com/meco-group/fatrop/blob/main/examples/ocp/ocp_impl_example_static.cpp>`_ for static polymorphism.
- **NLP level**: implement ``Nlp<OcpType>`` directly and fill the structured Jacobian and Hessian yourself, as ``NlpOcp`` (`nlp_ocp.hpp <https://github.com/meco-group/fatrop/blob/main/include/fatrop/ocp/nlp_ocp.hpp>`_) does.

Graph and dense problems are only available through the low-level interface.
See the `graph <https://github.com/meco-group/fatrop/tree/main/examples/graph>`_ and `dense <https://github.com/meco-group/fatrop/tree/main/examples/dense>`_ examples.

CasADi Interface
----------------

The CasADi interface offers:

- easy-to-use symbolic modelling
- state-of-the-art automatic differentiation
- access to other solvers than Fatrop

See the :doc:`Fatrop CasADi cookbook <fatrop_casadi_cookbook>`.
