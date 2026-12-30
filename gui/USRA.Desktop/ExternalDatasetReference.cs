namespace USRA.Desktop;

public sealed record ExternalDatasetReference(string Identifier, string Kind, string Location, string? Source = null);
