``MetalloGraph.llm_backend``
============================

Backend abstractions for model-backed graph extraction.

The OpenAI and Ollama backends are optional. Install the matching extras before
using them:

- ``MetalloGraph[llm]`` for OpenAI
- ``MetalloGraph[ollama]`` for Ollama

.. autoclass:: MetalloGraph.llm_backend.UsageRecord
   :members:

.. autoclass:: MetalloGraph.llm_backend.LLMBackend
   :members:
   :undoc-members:

.. autoclass:: MetalloGraph.llm_backend.OpenAIBackend
   :members:
   :undoc-members:

.. autoclass:: MetalloGraph.llm_backend.OllamaBackend
   :members:
   :undoc-members:
