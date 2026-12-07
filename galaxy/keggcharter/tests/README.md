### Test with unittest and planemo
```
python -m unittest discover -s tests -p test_adapter.py -v

planemo test \
    --no_cleanup \
    --conda_auto_init \
    --conda_auto_install \
    --conda_channels conda-forge,bioconda \
    keggcharter.xml
```
