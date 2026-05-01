"""FRACTURE Pipeline Extension System"""
from .base import PostProcessorExtension
from .registry import ExtensionRegistry, extension_registry
from . import cassiopeia_lineage  # Auto-register extensions
from . import cassiopeia_petracer  # Auto-register PE tracer extension
from . import bayes_chimera        # Auto-register Bayesian chimera scorer

__all__ = ['PostProcessorExtension', 'ExtensionRegistry', 'extension_registry']
