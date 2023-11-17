import os
from collections import namedtuple

TESTING = os.environ.get('TESTING', False)

if TESTING:
    bg_color = '#eeeeee'
    wbg_color = '#ffffff'
    fg_color = '#000000'
else:
    from wx.core import wx

    is_dark = wx.SystemSettings.GetAppearance().IsUsingDarkBackground()
    bg_color = '#343434' if is_dark else '#eeeeee'
    wbg_color = '#262626' if is_dark else '#ffffff'
    fg_color = '#eeeeee' if is_dark else '#000000'

item_default = {
    'error_color': '#ea7878',
    'label_color': fg_color,
    'help_color': fg_color,
    'description_color': fg_color,
    'full_width': False,
    'external_validator': {
        'cmd': '',
    }
}


PositionalArgument = namedtuple('PositionalArgument', "kwargs, gooey_kwargs")

positional_arguments = [
    PositionalArgument(
        kwargs={
            "dest": "fasta",
            "nargs": "?",
            "help": "Search database as codon fasta file",
            "metavar": "FILE"
        },
        gooey_kwargs={
            "widget": "FileChooser",
            "gooey_options": item_default
        }
    ),
    PositionalArgument(
        kwargs={
            "dest": "raw_file_location",
            "nargs": "?",
            "help": "Mass spec RAW file location",
            "metavar": "DIR"
        },
        gooey_kwargs={
            "widget": "DirChooser",
            "gooey_options": item_default
        }
    )
]


OptionalArgument = namedtuple('OptionalArgument', "args, kwargs, gooey_kwargs")

optional_arguments = [
    OptionalArgument(
        args=["-c", "--num_threads"],
        kwargs={
            "required": False,
            "help": "The number of threads used for processing by MSFragger and Crystal-C (default=1)",
            "metavar": "N",
            "type": int,
            "default": 1
        },
        gooey_kwargs={"gooey_options": item_default}
    ),
    OptionalArgument(
        args=["-p", "--output_dir_name"],
        kwargs={
            "required": False,
            "help": "Name of the output folder created within the given RAW file directory.",
            "default": "output",
        },
        gooey_kwargs={"gooey_options": item_default, "widget": "DirChooser"}
    ),
    OptionalArgument(
        args=["-v", "--verbose"],
        kwargs={
            "required": False,
            "help": "Turns on verbosity.",
            "default": False,
            "type": bool,
        },
        gooey_kwargs={"gooey_options": item_default}
    ),
    OptionalArgument(
        args=["-iq", "--ionquant"],
        kwargs={
            "required": False,
            "help": "Turns on the switch to run the additional IonQuant step.",
            "default": False,
            "type": bool,
        },
        gooey_kwargs={"gooey_options": item_default}
    ),
    OptionalArgument(
        args=["-cd", "--config_dir"],
        kwargs={
            "required": False,
            "help": "Folder, which contains the configuration files for MSFragger, Crystal-C and Shepherd "
                    "(open_search_params, crystal-c.params and shepherd.config).",
            "type": str,
        },
        gooey_kwargs={"gooey_options": item_default, "widget": "DirChooser"}
    ),
    OptionalArgument(
        args=["-fp", "--fragpipe_bin_dir"],
        kwargs={
            "required": False,
            "help": "Folder containing the fragpipe binary.",
            "type": str,
            "metavar": "DIR",
        },
        gooey_kwargs={"gooey_options": item_default, "widget": "DirChooser"}
    ),
]


def add_parser_arguments(parser, is_gooey_parser=False):
    for positional_argument in positional_arguments:
        if is_gooey_parser:
            positional_argument.kwargs.update(positional_argument.gooey_kwargs)
        parser.add_argument(**positional_argument.kwargs)

    for optional_argument in optional_arguments:
        if is_gooey_parser:
            optional_argument.kwargs.update(optional_argument.gooey_kwargs)
        parser.add_argument(*optional_argument.args, **optional_argument.kwargs)
