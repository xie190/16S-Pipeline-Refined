class PipelineError(RuntimeError):
    pass


class DependencyError(PipelineError):
    pass


class InputDataError(PipelineError):
    pass


class ReferenceDataError(PipelineError):
    pass
