Deployment
==========

MetalloGraph supports local development, Streamlit Cloud deployment for the
Streamlit app, and standard Python package builds for distribution.

Streamlit Cloud
---------------

1. Push the repository to GitHub.

2. Connect the repo on `Streamlit Cloud <https://share.streamlit.io>`_.

3. Set the **main file path** to ``MetalloGraph/app.py``.

4. Add your OpenAI API key in **Secrets management**:

   .. code-block:: toml

      OPENAI_API_KEY = "sk-..."

5. Deploy. The app reads secrets via ``st.secrets`` and falls back to
   environment variables for local development.

6. For privacy-safe public deployment, keep the default stateless mode or
   set:

   .. code-block:: toml

      MetalloGraph_MODE = "stateless"

   In stateless mode the app does not write user graphs, revisions, or HTML
   snapshots to server-side storage. Users must download the interactive HTML
   output to keep their work.

Local Development
-----------------

.. code-block:: bash

   pip install -e ".[streamlit]"
   export OPENAI_API_KEY="sk-..."
   export MetalloGraph_MODE=local
   streamlit run MetalloGraph/app.py

If you prefer local secrets instead of environment variables, create
``.streamlit/secrets.toml`` manually:

.. code-block:: toml

   OPENAI_API_KEY = "sk-..."
   MetalloGraph_MODE = "local"

Package Builds
--------------

The project uses `hatchling <https://hatch.pypa.io/>`_ as its build backend.
To build a source distribution and wheel locally:

.. code-block:: bash

   pip install build
   python -m build

This writes artifacts into ``dist/``. If you publish the package through a CI
pipeline, keep the release workflow aligned with the package metadata in
``pyproject.toml``.
