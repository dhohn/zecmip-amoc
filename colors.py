ModelNames = ['ACCESS-ESM1-5', 'CESM2', 'CanESM5', 'GFDL-ESM4', 'GISS-E2', 'MIROC-ES2L', 'MPI-ESM1-2-LR', 'NorESM2-LM',
              'UKESM1-0-LL']

Colours = ['xkcd:green', 'xkcd:blue', 'xkcd:pink', 'xkcd:red', 'xkcd:teal', 'xkcd:orange', 'xkcd:dark blue',
           'xkcd:sky blue', 'xkcd:purple']

colours_dict = {model_name: colour for model_name, colour in zip(ModelNames, Colours)}

colours_dict["GISS-E2-1-G-CC"] = colours_dict["GISS-E2"]
colours_dict["GISS-E2-1-G"] = colours_dict["GISS-E2"]

colours_dict = dict(sorted(colours_dict.items()))


def get_color(model: str) -> str:
    try:
        return colours_dict[model]
    except KeyError:
        return 'b'
