import os
import tempfile

# the tests keep nothing in the user's own folder (the cache of deconvolutions, settings)
os.environ.setdefault("FOCI_ANALYZER_HOME", tempfile.mkdtemp(prefix="fa-test-home-"))
