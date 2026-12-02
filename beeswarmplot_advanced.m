function beeswarmplot_advanced(BeeData, pos, width, properties)
            % BEESWARMPLOT_ADVANCED(BeeData, pos, width, properties)  creates a
            % beeswarm plot , i.e. point distributions where jitter has been added to
            % the x-position of the data points to avoid overlap.
            % INPUTS:
            %      - 'BeeData':     1D vector of numbers
            %      - 'pos':         x-value(vertical plot) or y-value(horizontal plot)
            %                       at which the plot should be located
            %      - 'width':       Total width of the swarm.
            %      - 'properties':  Properties which specify how the swarm should look
            %                       like
            % DEFAULT PROPERTIES:
            %       PROPERTY                        DEFAULT VALUE       DESCRIPTION
            %       -----------------------------------------------------------------------------------------------------------------------------------------------------
            %       properties.Orientation =        'vertical'          %(Set how the box plot should be oriented 'vertical' or 'horizontal')
            %       properties.MarkerType =         'o'                 %(Marker type)
            %       properties.MarkerFaceColor =    'k'                 %(Marker face color)
            %       properties.MarkerEdgeColor =    'none'              %(Marker edge color)
            %       properties.MarkerSize =         1                   %(Marker size)
            % Version: 12-May-2020; Yannick (MATLAB 2020a)

            % ----- Prepare data -----
            % Replace not given property values by defaults
            if nargin < 4
                properties = 'default';
            end
            properties = FillEmptySwarmPropertyValues(properties);
            % Exclude NaNs
            data.all = BeeData(~isnan(BeeData));
            % reshape
            data.all = reshape(data.all, [length(data.all),1]);
            % Get length of input
            data.N_Bees = length(data.all);
            % Get range of data
            data.range = range(data.all);
            % Sort data
            data.all = sort(data.all);
            % ----- Use the data's density to spread it -----
            % Get the probability density estimate for the sample data
            [density, value] = ksdensity(data.all, 'NumPoints', data.N_Bees*2, 'BoundaryCorrection', 'reflection');
            % Scale data
            density = density/max(density);
            % Cut density to be the min and max of the original data
            xVec = interp1(value, density, data.all);
            % Get the spread
            spreadVec = width*(rand(data.N_Bees,1)-0.5).*xVec;
            spreadVec = spreadVec+pos;
            % Plot spread
            switch properties.Orientation
                case 'vertical'
                    plot(spreadVec, data.all, properties.MarkerType,...
                        'MarkerFaceColor', properties.MarkerFaceColor,...
                        'MarkerEdgeColor', properties.MarkerEdgeColor,...
                        'MarkerSize', properties.MarkerSize)
                case 'horizontal'
                    plot(data.all, spreadVec,...
                        properties.MarkerType,...
                        'MarkerFaceColor', properties.MarkerFaceColor,...
                        'MarkerEdgeColor', properties.MarkerEdgeColor,...
                        'MarkerSize', properties.MarkerSize)
            end%switch orientation
        end%FCN:beeswarmplot_advanced

        function out = FillEmptySwarmPropertyValues(properties)
            % FillEmptyPropertyValues(properties) checks whether a property has been
            % set by the user. If not, replace it by its default value. If no property
            % value has been set, completely use defaults.
            % Set default values
            default.BinSize =            0.1;                 %(Value between 0 and 1 to evenly bin the range of the data. Leave empty for automatic binning)
            default.Orientation =        'vertical';          %(Set how the box plot should be oriented 'vertical' or 'horizontal')
            default.MarkerType =         'o';                 %(Marker type)
            default.MarkerFaceColor =    'k';                 %(Marker face color)
            default.MarkerEdgeColor =    'none';              %(Marker edge color)
            default.MarkerSize =         1;                 %(Marker size)
            % If the user has not given any property, completely use the default
            % settings. Alternatively, check for missing property values and fill gaps
            % with default values
            if strcmp(properties, 'default')
                out = default;
            else
                % Get field names in order to be able to iterate over each property to
                % check whether it has been given by the user
                FieldNames = fieldnames(default);
                % Iterate over all field names and check whether to fill a gap or not
                for iProp = 1:length(FieldNames)
                    if ~isfield(properties, FieldNames{iProp})
                        out.(FieldNames{iProp}) = default.(FieldNames{iProp});
                    else
                        out.(FieldNames{iProp}) = properties.(FieldNames{iProp});
                    end%if prperty has not been set
                end%iProp

            end%if completely use default values
        end%FCN:FillEmptySwarmPropertyValues

        